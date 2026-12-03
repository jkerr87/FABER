function out = run_faber_environment(budget,cfg)
% UTC sunlight scheduling and PM4 EPS replay for selected Phase A operations.
% A Phase A result can be supplied directly. Omit it for a reference retrieval.
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root,fullfile(root,'ORBMECH'),fullfile(root,'ProximityOps'), ...
    fullfile(root,'Environment'), ...
    fullfile(root,'MonteCarlo','FABER_safety_v3_nine_phase'),'-begin');
if nargin<1 || isempty(budget)
    budget = MA_vehicle_budget_phaseA(struct('N_RPO_MC',30,'captureWait_min',45));
end
if nargin<2, cfg=struct(); end
cfg = inputs(cfg,budget);
mu = 1e9*astroConstants(13);
Re = 1000*astroConstants(23);
gmatCluster = "";
if cfg.useGMAT, gmatCluster = cfg.cluster; end
solar = FABER_environment_solar(cfg.epochUTC,cfg.maxDays,cfg.useToolbox,gmatCluster);

% Preserve the unretimed Phase A reference alongside the gated schedule.
reference = FABER_environment_schedule(budget,cfg,solar,mu,Re,false);
planning = struct('Candidates',0,'Diagnostic',"",'SelectedTrial',NaN,'UsedAlternate',false,'DepartureDelay_min',0,'DepartureTrials',0);
departureBudget = budget;
scheduleCfg = cfg;
sweep = table();

if ~isempty(cfg.sweepHoldStrategies)
    [plan,departureBudget,scheduleCfg,sweep,planning] = ...
        sweepSchedules(budget,cfg,solar,mu,Re,planning);
else
    plan = FABER_environment_schedule(budget,cfg,solar,mu,Re,true);
end
if isempty(sweep) && cfg.replanSunlightRPO && any(plan.retrievalSummary.Status~="Delivered")

    [screen,diagnostic] = FABER_environment_rpo_candidates(budget,cfg,mu/1e9,Re/1000);
    planning.Candidates = diagnostic.Candidates;
    planning.Diagnostic = diagnostic.Diagnostic;
    best = rpoProgress(plan);

    if diagnostic.Candidates>0

        for i = diagnostic.CandidateIds(1:min(end,cfg.sunlightRpoSearchLimit))'
            
            screen.RPO_MC.SelectedCycle = i;
            candidate = FABER_environment_schedule(screen,cfg,solar,mu,Re,true);
            score = rpoProgress(candidate);
            
            if score>best
                
                plan = candidate;
                departureBudget = screen;
                best = score;
                planning.SelectedTrial = i;
                planning.UsedAlternate = true;

            end
            if all(candidate.retrievalSummary.Status=="Delivered"), break; end
        end
    end
end
if isempty(sweep) && any(plan.retrievalSummary.Status~="Delivered") && ...
        any(plan.issues.Vehicle=="Taxi" & (contains(plan.issues.Reason,"sunlight", ...
        'IgnoreCase',true) | contains(plan.issues.Reason,"eclipse",'IgnoreCase',true)))
    best = rpoProgress(plan);
    for delay = cfg.taxiDepartureSearch_min(:)'
        trial = cfg;
        trial.taxiInitialWait_s = delay*60;
        candidate = FABER_environment_schedule(departureBudget,trial,solar,mu,Re,true);
        planning.DepartureTrials = planning.DepartureTrials+1;
        score = rpoProgress(candidate);
        if score>best
            plan = candidate;
            best = score;
            planning.DepartureDelay_min = delay;
            scheduleCfg = trial;
        end
        if all(candidate.retrievalSummary.Status=="Delivered"), break; end
    end
end
names = ["Taxi","Atlante","Kiki 1","Kiki 2","Rango 1","Rango 2"];
kikiTrials = table();
if ~isempty(cfg.kikiDepartureSearch_min)
    [plan,scheduleCfg,kikiTrials] = searchKikiDepartures(departureBudget,scheduleCfg,solar,mu,Re,names);
elseif cfg.chargeAsNeeded && ~isempty(plan.assemblySorties)
    for attempt = 1:3*size(cfg.assemblyCharge_min,1)
        [powerEdges,powerMid] = sampleTimes(plan,cfg.sampleStep_s);
        powerStates = sampledTracks(plan,powerMid,names);
        [powerSun,powerAspect] = lighting(solar,powerMid,powerStates,cfg,Re);
        [dispatch,powerSummary] = runEPS(cfg,plan,powerEdges,powerSun,powerAspect, ...
            names,budget.cfg.missionYears);
        chargePlan = nextSortieCharge(plan.assemblySorties,dispatch,powerSummary,scheduleCfg);
        if isequal(chargePlan,scheduleCfg.assemblyCharge_min), break; end
        fprintf('EPS recharge adjustment %d of %d. Rechecking the schedule.\n', ...
            attempt,3*size(cfg.assemblyCharge_min,1));
        scheduleCfg.assemblyCharge_min = chargePlan;
        plan = FABER_environment_schedule(departureBudget,scheduleCfg,solar,mu,Re,true);
    end
end
cfg.assemblyCharge_min = scheduleCfg.assemblyCharge_min;
cfg.kikiFollowupDelay_min = scheduleCfg.kikiFollowupDelay_min;
cfg.kikiChargeByVisit_min = scheduleCfg.kikiChargeByVisit_min;
cfg.rangoHostChargeByVisit_min = scheduleCfg.rangoHostChargeByVisit_min;
cfg.rangoInitialHostChargeByVisit_min = scheduleCfg.rangoInitialHostChargeByVisit_min;
cfg.taxiInitialWait_s = scheduleCfg.taxiInitialWait_s;
cfg.kikiStartShift_min = scheduleCfg.kikiStartShift_min;
cfg.rpoExtraHomingHolds = scheduleCfg.rpoExtraHomingHolds;
cfg.assemblyExtraHolds = scheduleCfg.assemblyExtraHolds;
[edges,mid] = sampleTimes(plan,cfg.sampleStep_s);
[states,uses,labels] = sampledTracks(plan,mid,names);
[frac,aspect,beta] = lighting(solar,mid,states,cfg,Re);
[toolboxFractions,toolboxIntervals,toolboxDiagnostic] = toolboxAudit(plan,mid,names,cfg);
combined = frac;
hasToolbox = isfinite(toolboxFractions);
combined(hasToolbox) = min(frac(hasToolbox),toolboxFractions(hasToolbox));
scheduledViolations = uses & (~isfinite(combined) | combined<cfg.sunRequiredFraction);
lightTrace = traceTable(cfg.epochUTC,mid,names,labels,states,aspect,beta, ...
    frac,toolboxFractions,combined,uses,scheduledViolations);
[referenceEdges,refMid] = sampleTimes(reference,cfg.sampleStep_s);
[refState,refUses,refLabels] = sampledTracks(reference,refMid,names);
[refFraction,refAspect,refBeta] = lighting(solar,refMid,refState,cfg,Re);
referenceTrace = traceTable(cfg.epochUTC,refMid,names,refLabels,refState, ...
    refAspect,refBeta,refFraction,nan(size(refFraction)),refFraction,refUses, ...
    refUses & (~isfinite(refFraction) | refFraction<cfg.sunRequiredFraction));
lightingSummary = table(names',sum(diff(edges).*(combined>=1-1e-9),1)'/60, ...
    sum(diff(edges).*(combined>0 & combined<1-1e-9),1)'/60, ...
    sum(diff(edges).*(combined==0 & isfinite(frac)),1)'/60, ...
    sum(diff(edges).*~isfinite(frac),1)'/60, ...
    sum(diff(edges).*scheduledViolations,1)'/60, ...
    'VariableNames',{'Vehicle','Sunlight_min','Penumbra_min','Umbra_min', ...
    'UnknownPosition_min','SunRequiredViolation_min'});

[eps,epsSummary,lifetime,cycles,charge,batteryHistogram] = runEPS(cfg,plan,edges, ...
    combined,aspect,names,budget.cfg.missionYears);

out = struct('options',cfg,'lightingSource',solar.source,'toolboxDiagnostic',toolboxDiagnostic, ...
    'events',eventLighting(plan.events,cfg,edges,names,combined,aspect), ...
    'links',withUTC(plan.links,cfg.epochUTC), ...
    'holds',withUTC(plan.holds,cfg.epochUTC),'openItems',plan.issues, ...
    'lightingTrace',lightTrace,'lightingSummary',lightingSummary,'eclipseIntervals', ...
    computedIntervals(edges,combined,frac,names,cfg.epochUTC), ...
        'toolboxEclipseIntervals',toolboxIntervals, ...
    'referenceEvents',eventLighting(reference.events,cfg,referenceEdges,names,refFraction,refAspect), ...
    'referenceLightingTrace',referenceTrace, ...
    'eps',eps,'epsSummary',epsSummary,'dutyCycle',dutyCycle(eps,names,combined), ...
    'chargeSummary',charge,'batteryLifetime',lifetime, ...
    'batteryCycles',cycles,'batteryHistogram',batteryHistogram, ...
    'returnLambert',plan.returnLambert,'holdRecoveryDV_mps',plan.recoveryDV_mps, ...
    'retrievalSummary',retrievalUTC(plan.retrievalSummary,cfg.epochUTC), ...
    'referenceRetrievalSummary',retrievalUTC(reference.retrievalSummary,cfg.epochUTC), ...
    'retrievalArcs',{plan.retrievalArcs}, ...
        'completedAssemblyModules',plan.completedModules,'assemblySorties',plan.assemblySorties, ...
    'assemblyHoldPoints',plan.assemblyHoldPoints, ...
    'assemblyHoldKOZ_m',plan.assemblyHoldKOZ_m, ...
    'rpoPlanning',planning, ...
    'assemblyReferencePaths',{assemblyPaths(budget,cfg.assemblyModuleIndices)});


out.gmatEclipseIntervals = solar.gmatEclipseIntervals;
out.scheduleSweep = sweep;
out.kikiDepartureTrials = kikiTrials;
targetPct = 100*cfg.rangoChargeTargetSoC;
partial = cfg.chargeRangoAfterBatch & startsWith(charge.Sender,"Kiki") & ...
    startsWith(charge.Receiver,"Rango") & charge.EndSoC_pct<targetPct-1e-7;
for i = find(partial)'
    out.openItems(end+1,:) = {charge.Receiver(i),"Rango charge target before handover", ...
        charge.End_s(i),sprintf('Rango reached %.2f%% SoC. Cargo handover requires %.2f%%.', ...
        charge.EndSoC_pct(i),targetPct)};
end
out.openItems.UTC = cfg.epochUTC+seconds(out.openItems.Epoch_s);
out.assemblyHoldPoints.ArrivalUTC = cfg.epochUTC+seconds(out.assemblyHoldPoints.Arrival_s);
out.assemblyHoldPoints.RequiredKOZ_m = repmat(plan.assemblyHoldKOZ_m,height(out.assemblyHoldPoints),1);
out.scheduleReady = isempty(plan.issues) && ~any(scheduledViolations,'all');
out.rangoRechargeIntervals = table();
out.rangoMissedCharge = table();
if cfg.rangoServiceByDeadline
    [out.rangoRechargeIntervals,out.rangoMissedCharge] = rangoChargeAudit( ...
        cfg,plan,eps,edges,combined,aspect,names,budget.cfg.missionYears);
    disp(out.rangoRechargeIntervals);
    disp(out.rangoMissedCharge);
end
out.epsReady = all(epsSummary.Pass) && ~any(partial);
out.turnaroundReady = all(epsSummary.EndTargetPass);
out.ready = out.scheduleReady && out.epsReady;
out.figures = gobjects(0);
out.figureTabs = gobjects(0);

if cfg.makePlots
    [out.figures,out.figureTabs] = FABER_environment_plots(out,plan,reference,solar,names,Re);
end

if strlength(cfg.outputFolder)>0
    saveOutputs(out);
end

disp(out.retrievalSummary);
disp(out.lightingSummary);
disp(out.epsSummary);

if ~isempty(out.openItems), disp(out.openItems); end
end

function minutes = nextSortieCharge(sorties,run,summary,cfg)
minutes = cfg.assemblyCharge_min;
if cfg.chargeRangoAfterBatch && ~cfg.allowEarlyKikiTopup, return; end
floorEnergy = min(run.E,[],1)-summary.MinReserveMargin_kWh';
for i = 1:height(sorties)
    row = sorties(i,:);
    [~,start] = min(abs(run.t-row.LoadStart_s/60));
    [~,finish] = min(abs(run.t-row.BerthEnd_s/60));
    v = [row.Pair+2,row.Pair+4];
    samples = start:finish-1;
    if isempty(samples), continue; end

    % Recover the energy needed for unmet load as well as the reserve.
    % Do not infer the deficit from SoC alone because dispatch clips it at Emin.
    unmet = [zeros(1,2);cumsum(run.unserved(samples,v).*run.dt_h(samples),1)]/0.90;
    required = max(floorEnergy(v)-min(run.E(start:finish,v)-unmet,[],1),0);
    headroom = max(run.EOL(v)-run.E(start,v),0);
    required = min(required,headroom);
    if ~cfg.retainRangoForRelocations || cfg.rangoStaysOnHost, required(2) = 0; end
    if all(required<1e-5), continue; end

    rate = min(max(run.assemblyChargeNet_kW,0),run.chargeLimit(start,v))*0.85;
    chargeable = required>=1e-5 & rate>0;
    % A Rango charge can also replenish Kiki via the Atlante feed.
    if chargeable(2), chargeable(1) = false; end
    if any(chargeable)
        extra = ceil(120*required(chargeable)./rate(chargeable))/2;
        minutes(row.Queue,chargeable) = minutes(row.Queue,chargeable)+extra;
        return;
    end
end
end

function [plan,settings,trials] = searchKikiDepartures(budget,settings,solar,mu,Re,names)
% Evaluate a prefix of the campaign so later activities cannot mask a failure.
count = size(settings.assemblyCharge_min,1);
settings.assemblyVisitLimit = 0;
plan = FABER_environment_schedule(budget,settings,solar,mu,Re,true);
trials = table('Size',[0 24], ...
    'VariableTypes',{'double','double','double','double','double','double','logical','logical','logical','logical', ...
        'string','double','string','double','double','double','double','logical','string', ...
        'double','double','logical','double','double'}, ...
    'VariableNames',{'Visit','Delay_min','HostCharge_min','MinReserveMargin_kWh', ...
    'RangoTarget_pct','RangoEndCharge_pct','RangoTargetPass','FullRangoCharge','SunlightPass','Accepted', ...
    'LimitingVehicle','MinReserveEpoch_min','LimitingActivity','UnservedEnergy_kWh','MissingCharge_kWh', ...
    'KikiFirstAtlanteCharge_min','KikiSecondAtlanteCharge_min','KikiAtlanteChargeTargetPass','FailureDetail', ...
    'RangoInitialHostCharge_min','RangoFirstHandoverSoC_pct','RangoFirstHandoverFull','RangoReserveDeadline_s','RangoChargeStart_s'});
waveSize = 1;
if settings.rangoServiceByDeadline, waveSize = numel(settings.assemblyPair); end
for firstJob = 1:waveSize:count
    jobs = firstJob:min(count,firstJob+waveSize-1);
    job = firstJob;
    accepted = false;
    blockedEpoch = NaN;
    delays = settings.kikiDepartureSearch_min(:);
    delaySets = repmat(delays,1,numel(jobs));
    if numel(jobs)>1
        delaySets = unique([delaySets;zeros(size(delays)) delays;delays zeros(size(delays))],'rows','stable');
        [~,rank] = sort(max(delaySets,[],2)+sum(delaySets,2)/10000);
        delaySets = delaySets(rank,:);
    end
    urgency = [];
    while ~isempty(delaySets)
        if ~isempty(urgency)
            [~,rank] = sortrows([max(delaySets,[],2) delaySets(:,urgency)]);
            delaySets = delaySets(rank,:);
        end
        delaysThisTrial = delaySets(1,:);
        delaySets(1,:) = [];
        trial = settings;
        trial.assemblyVisitLimit = jobs(end);
        trial.kikiFollowupDelay_min(jobs) = delaysThisTrial;
        priorOrder = plan.assemblySorties.Queue.';
        serviceOrder = jobs;
        deadlines = nan(size(jobs));
        if firstJob>1 && waveSize>1
            trial.assemblyVisitOrder = [priorOrder jobs];
        end
        fprintf('Live Kiki visits %s of %d: departure delays %s min.\n', ...
            mat2str(jobs),count,mat2str(delaysThisTrial));
        % Retiming recharge can move the next transfer into a different
        % sunlight window. Rebuild and dispatch after each sizing update.

        for sizing = 1:10
            candidate = FABER_environment_schedule(budget,trial,solar,mu,Re,true);
            rows = cell(1,numel(jobs));
            if ~all(ismember(jobs,candidate.assemblySorties.Queue))
                break;
            end
            if isnan(blockedEpoch), blockedEpoch = min(candidate.assemblySorties.LoadStart_s); end
            [edges,mid] = sampleTimes(candidate,trial.sampleStep_s);
            [states,required] = sampledTracks(candidate,mid,names);
            [sun,aspect] = lighting(solar,mid,states,trial,Re);
            dispatch = runEPS(trial,candidate,edges,sun,aspect,names,budget.cfg.missionYears);
            if firstJob>1 && numel(jobs)>1 && sizing==1
                [serviceOrder,deadlines] = orderRangoServices(candidate,trial,jobs,dispatch,edges,sun,aspect,names,budget.cfg.missionYears);
                [~,urgency] = ismember(serviceOrder,jobs);
                trial.assemblyVisitOrder = [priorOrder serviceOrder];
                if ~isequal(serviceOrder,jobs), continue; end
            end
            updated = trial;
            waveAccepted = true;
            for j = 1:numel(serviceOrder)
                job = serviceOrder(j);
                chargeTargetPass = ~trial.kikiChargeAfterEveryRoundTrip;
                initialChargePass = ~trial.rangoRechargeBeforeHandover;
                initialSoC = NaN;
                sortie = candidate.assemblySorties(candidate.assemblySorties.Queue==job,:);
                hostCharges = find(candidate.links.Kind=="Charge" & ...
                    candidate.links.Sender=="Kiki "+sortie.Pair & ...
                    candidate.links.Receiver=="Rango "+sortie.Pair & ...
                    candidate.links.Start_s>=sortie.LoadStart_s & ...
                    candidate.links.End_s<=sortie.BerthEnd_s);
                if isempty(hostCharges), waveAccepted = false; continue; end
                charge = hostCharges(end);
                a = find(edges==candidate.links.Start_s(charge),1);
                z = find(edges==candidate.links.End_s(charge),1);
                rango = sortie.Pair+4;
                rate = 0.85*min(dispatch.assemblyChargeNet_kW(2),dispatch.chargeLimit(a,rango));
                initialChargePass = initialChargePass || numel(hostCharges)==1;
                if trial.rangoRechargeBeforeHandover && numel(hostCharges)==2
                    first = hostCharges(1);
                    firstStart = find(edges==candidate.links.Start_s(first),1);
                    firstEnd = candidate.links.End_s(first);
                    receiving = candidate.events.Vehicle==names(sortie.Pair+2) & ...
                        endsWith(candidate.events.Activity," handover to Rango") & ...
                        candidate.events.Start_s>=firstEnd & ...
                        candidate.events.Start_s<candidate.links.Start_s(charge);
                    handover = min([candidate.events.Start_s(receiving);Inf]);
                    if isfinite(handover)
                        initialSoC = dispatch.soc(edges==handover,rango);
                        initialChargePass = initialSoC>=100-1e-7;
                    end
                    firstRate = 0.85*min(dispatch.assemblyChargeNet_kW(2),dispatch.chargeLimit(firstStart,rango));
                    if firstRate>0 && (~initialChargePass || sizing==1)
                        deficit = max(0,dispatch.EOL(rango)-dispatch.E(firstStart,rango));
                        updated.rangoInitialHostChargeByVisit_min(job) = max(0.5,ceil(120*deficit/firstRate)/2);
                    end
                end
                if rate>0
                    target = trial.rangoChargeTargetSoC*dispatch.EOL(rango);
                    newMinutes = max(0.5,ceil(120*max(0,target-dispatch.E(a,rango))/rate)/2);
                    if dispatch.soc(z,rango)<100*trial.rangoChargeTargetSoC-1e-7 || sizing==1
                        updated.rangoHostChargeByVisit_min(job) = max(newMinutes,0.5);
                    end
                end
                if trial.kikiChargeAfterEveryRoundTrip
                    kiki = sortie.Pair+2;
                    links = candidate.links;
                    dock = find(links.Kind=="Charge" & links.Sender=="Atlante" & ...
                        links.Receiver==names(kiki) & links.Start_s>=sortie.LoadStart_s);
                    [~,order] = sort(links.Start_s(dock));
                    dock = dock(order);
                    expectedStops = 1+(numel(hostCharges)==2 || ~trial.rangoServiceByDeadline);
                    chargeTargetPass = numel(dock)==expectedStops;
                    if chargeTargetPass
                        for stop = 1:numel(dock)
                            startEdge = find(edges==links.Start_s(dock(stop)),1);
                            endEdge = find(edges==links.End_s(dock(stop)),1);
                            kikiRate = 0.85*min(dispatch.assemblyChargeNet_kW(1),dispatch.chargeLimit(startEdge,kiki));
                            fullAtBerth = dispatch.soc(endEdge,kiki)>=100-1e-7;
                            chargeTargetPass = chargeTargetPass && fullAtBerth;
                            if kikiRate>0 && (~fullAtBerth || sizing==1)
                                deficit = max(0,dispatch.EOL(kiki)-dispatch.E(startEdge,kiki));
                                updated.kikiChargeByVisit_min(job,stop+2-expectedStops) = max(0.5,ceil(120*deficit/kikiRate)/2);
                            end
                        end
                    end
                end
            margin = NaN;
            endSoC = NaN;
            targetPass = false;
            full = false;
            sunPass = false;
            limitingVehicle = "";
            reserveEpoch = NaN;
            limitingActivity = "";
            unservedEnergy = NaN;
            missingCharge = NaN;
            failureDetail = "";
            if ~isempty(charge)
                v = 2:6;
                cutoff = sortie.BerthEnd_s;
                if trial.kikiChargeAfterEveryRoundTrip && chargeTargetPass
                    cutoff = max(cutoff,links.End_s(dock(end)));
                end
                if ~isempty(trial.assemblyPairStagger_min)
                    cutoff = max([cutoff;candidate.assemblySorties.BerthEnd_s]);
                    if trial.kikiChargeAfterEveryRoundTrip && chargeTargetPass
                        atlanteCharges = links.Kind=="Charge" & links.Sender=="Atlante" & ...
                            ismember(links.Receiver,names(3:4));
                        cutoff = max([cutoff;links.End_s(atlanteCharges)]);
                    end
                end
                samples = edges(2:end)<=cutoff;
                reserveMargins = min(dispatch.E(1:end-1,v),dispatch.E(2:end,v)) - ...
                    dispatch.floorEnergy(:,v)-dispatch.safeReserve_kWh(v);
                reserveMargins = reserveMargins(samples,:);
                [margin,index] = min(reserveMargins(:));
                [epochIndex,vehicleIndex] = ind2sub(size(reserveMargins),index);
                limitingVehicle = names(v(vehicleIndex));
                intervalsUpToReturn = find(samples);
                precedingInterval = intervalsUpToReturn(epochIndex);
                reserveEpoch = edges(precedingInterval+1)/60;
                events = candidate.events;
                active = events.Vehicle==limitingVehicle & events.Start_s<=mid(precedingInterval) & ...
                    events.End_s>mid(precedingInterval);
                if any(active), limitingActivity = events.Activity(find(active,1,'last')); end
                unservedEnergy = sum(dispatch.unserved(samples,v).*dispatch.dt_h(samples),'all');
                missingCharge = sum(dispatch.missingLink(samples,v).*dispatch.dt_h(samples),'all');
                endSoC = dispatch.soc(z,rango);
                full = endSoC>=100-1e-7;
                targetPass = endSoC>=100*trial.rangoChargeTargetSoC-1e-7;
                sunPass = ~any(required(samples,v) & ...
                    (~isfinite(sun(samples,v)) | sun(samples,v)<trial.sunRequiredFraction),'all');
                accepted = targetPass && initialChargePass && chargeTargetPass && sunPass && margin>=-1e-7 && ...
                    ~any(dispatch.unserved(samples,v)>1e-7,'all') && ...
                    ~any(dispatch.missingLink(samples,v)>1e-7,'all');
                if ~accepted
                    failureDetail = describeRejectedDeparture(dispatch,candidate.links,edges,cutoff, ...
                        names,sortie,trial,charge,z,targetPass,chargeTargetPass,sunPass);
                    if ~initialChargePass
                        if isfinite(initialSoC)
                            deficit = dispatch.EOL(rango)*(1-initialSoC/100);
                            firstIssue = sprintf('%s needs %.4f kWh more stored energy before the first handover.', ...
                                names(rango),deficit);
                        else
                            firstIssue = names(rango)+" has no verified charge before the first handover.";
                        end
                        failureDetail = string(firstIssue)+" "+failureDetail;
                    end
                end
            elseif ~isempty(candidate.issues)
                issue = candidate.issues(end,:);
                failureDetail = issue.Vehicle+" — "+issue.Activity+". "+issue.Reason;
            else
                failureDetail = "No complete shuttle and host recharge were scheduled. Charge required is undetermined.";
            end
                initialHostMinutes = 0;
                firstAtlanteMinutes = 0;
                if numel(hostCharges)==2
                    initialHostMinutes = trial.rangoInitialHostChargeByVisit_min(job)*trial.rangoRechargeBeforeHandover;
                end
                if ~trial.rangoServiceByDeadline || numel(hostCharges)==2
                    firstAtlanteMinutes = trial.kikiChargeByVisit_min(job,1);
                end
                rows{j} = {job,trial.kikiFollowupDelay_min(job),trial.rangoHostChargeByVisit_min(job),margin, ...
                100*trial.rangoChargeTargetSoC,endSoC,targetPass,full,sunPass,accepted, ...
                limitingVehicle,reserveEpoch,limitingActivity,unservedEnergy,missingCharge, ...
                firstAtlanteMinutes,trial.kikiChargeByVisit_min(job,2),chargeTargetPass,failureDetail, ...
                initialHostMinutes, ...
                initialSoC,trial.rangoRechargeBeforeHandover && isfinite(initialSoC) && initialChargePass, ...
                    deadlines(jobs==job),candidate.links.Start_s(charge)};
                waveAccepted = waveAccepted && accepted;
            end
            accepted = waveAccepted && all(~cellfun(@isempty,rows));
            if sizing<10 && ~isequaln(updated,trial)
                trial = updated;
                continue;
            end
            break;
        end
        if all(cellfun(@isempty,rows))
            detail = "No complete joint shuttle schedule.";
            if ~isempty(candidate.issues)
                issue = candidate.issues(end,:);
                detail = issue.Vehicle+" "+issue.Activity+". "+issue.Reason;
            end
            for j = 1:numel(jobs)
                trials(end+1,:) = {jobs(j),delaysThisTrial(j),NaN,NaN, ...
                    100*trial.rangoChargeTargetSoC,NaN,false,false,false,false, ...
                    "",NaN,"",NaN,NaN,NaN,NaN,false,detail,NaN,NaN,false,NaN,NaN};
            end
        end
        for row = rows
            if isempty(row{1}), continue; end
            values = row{1};
            values{10} = accepted;
            if ~accepted && strlength(values{19})==0
                values{19} = "The other pair failed the joint schedule check.";
            end
            trials(end+1,:) = values;
        end
        if all(cellfun(@isempty,rows)), accepted = false; end
        if accepted
            plan = candidate;
            settings = trial;
            break;
        end
    end
    if ~accepted
        job = jobs(1);
        epoch = max([0;plan.assemblySorties.BerthEnd_s]);
        if isfinite(blockedEpoch), epoch = max(epoch,blockedEpoch); end
        plan.issues(end+1,:) = {"Kiki "+settings.assemblyPair(1+mod(job-1,numel(settings.assemblyPair))), ...
            "Next box and recharge shuttle",epoch, ...
            sprintf('Visits %s have no verified joint departure schedule in the tested sunlight and EPS windows.',mat2str(jobs))};
        break;
    end
end
end

function [order,deadlines] = orderRangoServices(plan,cfg,jobs,nominal,edges,sun,aspect,names,years)
% Forecast when each Rango would reach nominal reserve without this service.
% The contingency floor lets the counterfactual trace cross nominal reserve.
deadlines = inf(size(jobs));
for n = 1:numel(jobs)
    sortie = plan.assemblySorties(plan.assemblySorties.Queue==jobs(n),:);
    v = sortie.Pair+4;
    links = plan.links;
    service = find(links.Kind=="Charge" & links.Receiver==names(v) & ...
        links.Start_s>=sortie.LoadStart_s & links.End_s<=sortie.BerthEnd_s,1,'last');
    if isempty(service), continue; end
    without = plan;
    without.links(service,:) = [];
    probe = cfg;
    probe.rangoContingencyPair = sortie.Pair;
    run = runEPS(probe,without,edges,sun,aspect,names,years);
    threshold = nominal.Emin(v)+nominal.safeReserve_kWh(v);
    prior = links.Kind=="Charge" & links.Receiver==names(v) & links.End_s<=links.Start_s(service);
    from = max([0;links.End_s(prior)]);
    hit = find(edges>=from & run.E(:,v)<threshold,1);
    if ~isempty(hit)
        deadlines(n) = edges(hit);
    end
end
[~,rank] = sort(deadlines,'ascend');
order = jobs(rank);
end

function [intervals,missed] = rangoChargeAudit(cfg,plan,nominal,edges,sun,aspect,names,years)
intervals = table('Size',[0 7],'VariableTypes',{'string','double','double','double','double','double','logical'}, ...
    'VariableNames',{'Vehicle','From_s','To_s','Minutes','StoredEnergyDrop_kWh','MinSoC_pct','NextRechargeScheduled'});
missed = table('Size',[0 10],'VariableTypes', ...
    {'string','double','double','double','double','double','double','logical','logical','logical'}, ...
    'VariableNames',{'Vehicle','MissedStart_s','NextRecharge_s','MinSoC_pct','ReserveMargin_kWh', ...
    'Unserved_kWh','AdditionalStoredEnergy_kWh','HasRecoveryCharge','Survives','Pass'});
for pair = cfg.assemblyPair(:)'
    v = pair+4;
    charges = find(plan.links.Kind=="Charge" & plan.links.Receiver==names(v));
    [~,rank] = sort(plan.links.Start_s(charges));
    charges = charges(rank);
    for j = 1:numel(charges)
        previousEnd = plan.links.End_s(charges(j));
        hasNext = j<numel(charges);
        nextStart = edges(end);
        if hasNext, nextStart = plan.links.Start_s(charges(j+1)); end
        between = edges>=previousEnd & edges<=nextStart;
        drop = nominal.E(edges==previousEnd,v)-min(nominal.E(between,v));
        intervals(end+1,:) = {names(v),previousEnd,nextStart,(nextStart-previousEnd)/60, ...
            drop,min(nominal.soc(between,v)),hasNext};
        if j~=2
            % Keep first deployment charge and skip the first subsequent service.
            continue;
        end
        start = plan.links.Start_s(charges(j));
        without = plan;
        without.links(charges(j),:) = [];
        probe = cfg;
        probe.rangoContingencyPair = pair;
        run = runEPS(probe,without,edges,sun,aspect,names,years);
        recoveryEnd = nextStart;
        if hasNext, recoveryEnd = plan.links.End_s(charges(j+1)); end
        window = edges>=start & edges<=recoveryEnd;
        samples = edges(1:end-1)>=start & edges(2:end)<=recoveryEnd;
        margin = min(run.E(window,v))-run.Emin(v)-run.safeReserve_kWh(v);
        unserved = sum(run.unserved(samples,v).*run.dt_h(samples));
        deficit = NaN;
        if hasNext, deficit = max(0,nominal.EOL(v)-run.E(edges==recoveryEnd,v)); end
        survives = margin>=-1e-7 && unserved<1e-7;
        pass = survives && hasNext && deficit<1e-7;
        if ~hasNext, nextStart = NaN; end
        missed(end+1,:) = {names(v),start,nextStart,min(run.soc(window,v)),margin,unserved,deficit,hasNext,survives,pass};
    end
end
end
function detail = describeRejectedDeparture(run,links,edges,cutoff,names,sortie,cfg, ...
        charge,hostEnd,hostPass,kikiPass,sunPass)
parts = strings(0,1);
if ~sunPass
    parts(end+1) = "A sunlight-required operation falls outside its allowed window.";
end
if ~hostPass
    rango = sortie.Pair+4;
    deficit = run.EOL(rango)*cfg.rangoChargeTargetSoC-run.E(hostEnd,rango);
    parts(end+1) = sprintf('%s needs %.4f kWh more stored energy at the end of host recharge.', ...
        names(rango),deficit);
end
kiki = sortie.Pair+2;
dock = links.Kind=="Charge" & links.Sender=="Atlante" & links.Receiver==names(kiki) & ...
    links.Start_s>=sortie.LoadStart_s;
if cfg.kikiChargeAfterEveryRoundTrip
    stops = sort(links.End_s(dock));
    if isempty(stops) || (~cfg.rangoServiceByDeadline && numel(stops)~=2)
        parts(end+1) = names(kiki)+" is missing a scheduled Atlante recharge.";
    elseif ~kikiPass
        [~,stopEdges] = ismember(stops,edges);
        for j = 1:numel(stops)
            deficit = run.EOL(kiki)-run.E(stopEdges(j),kiki);
            if deficit>1e-7
                parts(end+1) = sprintf('%s needs %.4f kWh more stored energy at Atlante charge %d.', ...
                    names(kiki),deficit,j);
            end
        end
    end
end

% Reconstruct requested energy with rated links available. This removes
% dispatch clipping and isolates capacity from delivered-power shortfalls.
diagnosticEnd = max([cutoff;links.End_s(charge);links.End_s(dock)]);
samples = edges(2:end)<=diagnosticEnd;
atlanteShortfall = run.Emin(2)+run.safeReserve_kWh(2)-min(run.E(edges<=diagnosticEnd,2));
if atlanteShortfall>1e-7
    parts(end+1) = sprintf('Atlante fell %.4f kWh below its battery reserve.',atlanteShortfall);
end
net = run.pv(samples,:)+run.requestedRx(samples,:)-run.own(samples,:)-run.requestedTx(samples,:);
draw = (max(-net,0)/0.90-0.85*max(net,0)).*run.dt_h(samples);
depleted = run.EOL-run.E(1,:);
maxDepleted = depleted;
for i = 1:size(draw,1)
    depleted = max(0,depleted+draw(i,:));
    maxDepleted = max(maxDepleted,depleted);
end
for v = 3:6
    energyShortfall = maxDepleted(v)+run.safeReserve_kWh(v)-(run.EOL(v)-run.Emin(v));
    if energyShortfall<=1e-7, continue; end
    installedShortfall = energyShortfall/(run.DoD(v)*run.EOL(v)/run.installedCapacity_kWh(v));
    parts(end+1) = sprintf(['%s needs %.4f kWh more usable battery energy (about %.3f kWh more installed) ' ...
        'at these timings with requested link power available.'],names(v),energyShortfall,installedShortfall);
end
undelivered = sum(run.missingLink(samples,2:6).*run.dt_h(samples),'all');
if undelivered>1e-7
    parts(end+1) = sprintf('Charging sources left %.4f kWh undelivered on the requested links.',undelivered);
end
unserved = sum(run.unserved(samples,2:6).*run.dt_h(samples),'all');
if unserved>1e-7
    parts(end+1) = sprintf('Dispatch left %.4f kWh of vehicle load unserved.',unserved);
end
if isempty(parts)
    parts = "The modeled reserve or power limit was exceeded. No standalone charge correction was identified.";
end
detail = strjoin(parts," ");
end

function paths = assemblyPaths(budget,indices)
paths = cell(0,1);
for i = indices(:)'
    x = budget.assemblyRelocations.bestRecords{i};
    if isempty(x), continue; end
    for direction = ["outbound","returnTrip"]
        leg = x.(direction);
        paths{end+1,1} = [leg.exitPath(1:3,:), ...
            leg.transferPath(1:3,2:end),leg.finalPath(1:3,2:end)]; %#ok<AGROW>
    end
end
end

function [best,selected,settings,trials,planning] = sweepSchedules(budget,cfg,solar,mu,Re,planning)
fprintf('Screening %d Monte Carlo draws for alternate RPO paths...\n',cfg.sunlightRpoTrials);
[screen,diagnostic] = FABER_environment_rpo_candidates(budget,cfg,mu/1e9,Re/1000);
planning.Candidates = diagnostic.Candidates;
planning.Diagnostic = diagnostic.Diagnostic;
ids = 0;
if diagnostic.Candidates>0
    alternates = diagnostic.CandidateIds(1:min(cfg.sunlightRpoSearchLimit,diagnostic.Candidates));
    ids = [ids;alternates(:)];
end
delays = cfg.taxiDepartureSearch_min(:);
searchKikiStart = ~isempty(cfg.kikiStartShiftSearch_min);
if searchKikiStart, delays = cfg.kikiStartShiftSearch_min(:); end
strategies = cfg.sweepHoldStrategies;
n = numel(ids)*numel(delays)*size(strategies,1);
fprintf('Scheduling %d combinations across %d hold strategies...\n',n,size(strategies,1));
rows = nan(n,12);
reason = strings(n,1);
kikiStartShift_min = zeros(n,1);
kikiCompletedLegs = zeros(n,1);
selected = budget;
settings = cfg;
bestProgress = -inf;
bestDV = inf;
bestEnd = inf;
bestRow = 0;
row = 0;
for strategy = 1:size(strategies,1)
    for candidate = 1:numel(ids)
        fprintf('Strategy %d/%d, path %d/%d (%d/%d combinations completed)\n', ...
            strategy,size(strategies,1),candidate,numel(ids),row,n);
        trialBudget = budget;
        if ids(candidate)>0
            trialBudget = screen;
            trialBudget.RPO_MC.SelectedCycle = ids(candidate);
        end
        for departure = 1:numel(delays)
            trial = cfg;
            trial.rpoExtraHomingHolds = strategies(strategy,1);
            trial.assemblyExtraHolds = strategies(strategy,2);
            if searchKikiStart
                trial.kikiStartShift_min = delays(departure);
            else
                trial.taxiInitialWait_s = delays(departure)*60;
            end
            p = FABER_environment_schedule(trialBudget,trial,solar,mu,Re,true);
            delivered = nnz(p.retrievalSummary.Status=="Delivered");
            installed = numel(p.completedModules);
            accepted = isempty(p.issues) && delivered==height(p.retrievalSummary) && ...
                installed==numel(cfg.assemblyModuleIndices)*cfg.assemblyVisitsPerDelivery;
            e = p.events;
            taxiDV = sum(e.DeltaV_mps(e.Vehicle=="Taxi"));
            kikiDV = sum(e.DeltaV_mps(startsWith(e.Vehicle,"Kiki")));
            dv = taxiDV+kikiDV;
            finish = max([0;e.End_s])/60;
            row = row+1;
            kikiStartShift_min(row) = trial.kikiStartShift_min;
            kikiCompletedLegs(row) = nnz(startsWith(e.Vehicle,"Kiki ") & ...
                endsWith(e.Activity," terminal arrival"));
            rows(row,:) = [strategy,candidate,ids(candidate),departure,trial.taxiInitialWait_s/60, ...
                delivered,installed,accepted,taxiDV,kikiDV,finish,height(p.holds)];
            if ~isempty(p.issues), reason(row) = p.issues.Activity(1)+": "+p.issues.Reason(1); end
            progress = 1e6*accepted+100*rpoProgress(p)+installed;
            if searchKikiStart
                % Break ties in favor of a shift that actually enabled flight.
                arrivals = kikiCompletedLegs(row);
                progress = progress+0.5*arrivals/(1+arrivals);
            end
            if progress>bestProgress || (progress==bestProgress && ...
                    (dv<bestDV || (dv==bestDV && finish<bestEnd)))
                best = p;
                selected = trialBudget;
                settings = trial;
                bestProgress = progress;
                bestDV = dv;
                bestEnd = finish;
                bestRow = row;
            end
        end
    end
end
trials = array2table(rows,'VariableNames',{'Strategy','CandidateRank','CandidateId', ...
    'DepartureRank','DepartureDelay_min','Delivered','Installed','ScheduleAccepted', ...
    'TaxiDV_mps','KikiFleetDV_mps','Finish_min','HoldRecords'});
trials.ScheduleAccepted = logical(trials.ScheduleAccepted);
trials.KikiStartShift_min = kikiStartShift_min;
trials.KikiCompletedLegs = kikiCompletedLegs;
trials.TaxiExtraHomingHolds = strategies(trials.Strategy,1);
trials.AssemblyExtraHolds = strategies(trials.Strategy,2);
trials.FirstIssue = reason;
trials.Selected = (1:n)'==bestRow;
planning.SelectedTrial = trials.CandidateId(bestRow);
planning.UsedAlternate = planning.SelectedTrial>0;
planning.DepartureDelay_min = trials.DepartureDelay_min(bestRow);
planning.DepartureTrials = n;
end

function score = rpoProgress(plan)
% Prefer a completed retrieval. Otherwise retain the furthest safely
% scheduled phase, independent of the number of standby intervals.
delivered = nnz(plan.retrievalSummary.Status=="Delivered");
labels = plan.events.Activity(plan.events.Vehicle=="Taxi" & plan.events.Retrieval==delivered+1);
stages = ["Outbound Lambert","Client Homing 1","Client Homing 2", ...
    "Client Closing 1","Client closing and final approach","Capture operations", ...
    "Return Lambert","Atlante Homing 1","Atlante Homing 2","Atlante Closing 1", ...
    "Atlante closing and final approach","Taxi to Atlante handover"];
completed = find(ismember(stages,labels));
score = max([0 completed],[],'all') + 20*delivered;
end

function cfg = inputs(given,budget)
cfg = struct('epochUTC',datetime(2038,1,1,'TimeZone','UTC'), ...
    'useToolbox',true,'useGMAT',false,'sampleStep_s',30,'searchStep_s',30,'sunGuard_s',60, ...
    'maxWait_s',6*3600,'assemblyExtraHolds',2,'assemblyHoldSublegMax_min',40,'rpoExtraHomingHolds',0,'assemblyDepartureSearchStep_s',900, ...
    'taxiDepartureSearch_min',[15 30 45 60],'sweepHoldStrategies',zeros(0,2), ...
    'taxiInitialWait_s',0,'maxDays',21,'aspectAxisLVLH',[0;1;0], ...
    'sunRequiredFraction',1-1e-8,'rpoHoldKeepOut_m',30,'assemblyHoldKeepOut_m',30, ...
    'assemblyHoldKOZFactor',1, ...
    'replanSunlightRPO',true,'rpoEntryHoldDistance_m',2000,'sunlightRpoTrials',30, ...
    'sunlightRpoSearchLimit',10,'sunlightRpoMaxTransfer_min',52, ...
    'sunlightRpoMaxClosing_min',22,'sunlightRpoMaxFinal_min',15, ...
    'holdErrorLVLH',[0.5;0.5;0.5;0.002;0.002;0.002], ...
    'maxHoldDrift_m',100,'holdContinuationPosition_m',0.01, ...
    'holdContinuationVelocity_mps',0.001,'recoveryTime_s',600,'recoveryIsp_s',293, ...
     'maxRecoveryDV_mps',1,'maxRecoverySpeed_mps',0.3, ...
    'clientHoldGeometry',struct(),'atlanteHoldGeometry',struct(),'assemblyHoldGeometry',struct(), ...
    'assemblyModuleIndices',1,'assemblyTimelineDetails',false,'preloadedModules',0,'modulesPerRetrieval',1, ...
    'retrievals',struct([]),'taxiDeparture_min',12,'taxiDryMass_kg',NaN, ...
    'assemblyPair',[1 2],'assemblyPairStagger_min',[],'independentKikiPorts',false, ...
    'captureRequiresSun',true,'captureActive_min',NaN, ...
    'installationRequiresSun',true, ...
    'retainRangoForRelocations',true,'rangoStaysOnHost',false, ...
    'rangoInstallationsPerVisit',1,'assemblyVisitsPerDelivery',1,'rangoHostCharge_min',55, ...
    'chargeRangoAfterBatch',false,'rangoRechargeBeforeHandover',false, ...
    'allowEarlyKikiTopup',true,'kikiChargeAfterEveryRoundTrip',false, ...
    'rangoServiceByDeadline',false,'assemblyVisitOrder',[],'rangoContingencyPair',0, ...
    'kikiDepartureSearch_min',[],'allowKikiAttachedWaits',true, ...
    'kikiStartShift_min',0,'kikiStartShiftSearch_min',[], ...
    'rangoChargePolicy',"full",'rangoStandbyAllowance_min',480, ...
    'rangoTransfer_min',16.67,'dockedPairSupport',true, ...
    'taxiHandover_min',budget.cfg.handoverWait_min,'kikiLoad_min',budget.cfg.veicLoading_min, ...
    'kikiHandover_min',5,'rangoAssembly_min',30,'rangoWelding_min',9,'rangoCooldown_min',2, ...
    'useBatteryN1',true,'assemblyBerth_min',5, ...
    'rangoChargeConnect_min',5,'chargeAsNeeded',true,'assemblyCharge_min',[], ...
    'kikiCharge_min',164.5, ...
    'rangoCharge_min',90.3,'kikiPort_kW',3,'rangoPort_kW',1.5, ...
     'standbyAfter_min',0,'dutyCycleZoom_min',600,'cluster',"ISS",'initialSoC',ones(1,6), ...
    'includeRefueling',false,'taxiRefuel_min',NaN,'atlanteTanker_min',NaN, ...
    'kikiRefuel_min',256.15,'postFluidTopup_min',105,'safeReserve_min',15,'chargeTargetSoC',1, ...
    'pvUsesAspect',false,'ignoreAtlanteReserveForPlots',false,'caseLabel',"", ...
    'journeyFraction',0,'makePlots',true,'exportPNG',true,'outputFolder',"");
% The PM4 reference charge window is used when Phase A has no Kiki charge input.
if isnan(cfg.kikiLoad_min), cfg.kikiLoad_min = 5; end
for f = string(fieldnames(given))'
    assert(isfield(cfg,f),'Unknown environment setting %s.',f);
    cfg.(f) = given.(f);
end
validateattributes(cfg.kikiStartShift_min,{'numeric'},{'scalar','real','finite','nonnegative'});
if ~isempty(cfg.kikiStartShiftSearch_min)
    validateattributes(cfg.kikiStartShiftSearch_min,{'numeric'},{'vector','real','finite','nonnegative'});
    assert(~isempty(cfg.sweepHoldStrategies),'Kiki start shift search requires a schedule sweep.');
end
cfg.epochUTC.TimeZone = 'UTC';
assert(isscalar(cfg.epochUTC) && ~isnat(cfg.epochUTC) && year(cfg.epochUTC)>=2038,'Supply an epoch in 2038 or later.');
cfg.cluster = upper(string(cfg.cluster));
if cfg.cluster=="SSO"
    if ~isfield(given,'kikiCharge_min'), cfg.kikiCharge_min = 167.4; end
    if ~isfield(given,'rangoCharge_min'), cfg.rangoCharge_min = 91.2; end
end
if ~isempty(cfg.sweepHoldStrategies)
    validateattributes(cfg.sweepHoldStrategies,{'numeric'}, ...
        {'2d','ncols',2,'integer','nonnegative','finite'});
    assert(all(cfg.sweepHoldStrategies(:,1)<=3) && all(cfg.sweepHoldStrategies(:,2)<=3), ...
        'Use up to three additional holds per leg in the sweep.');
    assert(~isempty(cfg.taxiDepartureSearch_min),'Supply departure delays for the schedule sweep.');
end
assert(isscalar(cfg.cluster) && any(cfg.cluster==["ISS","SSO"]),'Cluster must be ISS or SSO.');
ix = 1+(cfg.cluster=="SSO");
taxi = [529 539]; tanker = [667 405];
if isnan(cfg.taxiRefuel_min), cfg.taxiRefuel_min=taxi(ix); end
if isnan(cfg.atlanteTanker_min), cfg.atlanteTanker_min=tanker(ix); end
validateattributes(cfg.taxiRefuel_min,{'numeric'},{'scalar','finite','>=',10.84});
validateattributes(cfg.chargeTargetSoC,{'numeric'},{'scalar','finite','>=',0.65,'<=',1});
validateattributes(cfg.aspectAxisLVLH,{'numeric'},{'vector','numel',3,'finite'});
assert(norm(cfg.aspectAxisLVLH)>0,'Aspect axis cannot be zero.');
cfg.aspectAxisLVLH = cfg.aspectAxisLVLH(:)/norm(cfg.aspectAxisLVLH);
validateattributes(cfg.rpoEntryHoldDistance_m,{'numeric'},{'scalar','finite','positive'});
for f = ["sunlightRpoTrials","sunlightRpoSearchLimit"]
    validateattributes(cfg.(f),{'numeric'},{'scalar','integer','finite','positive'});
end
validateattributes(cfg.sunlightRpoMaxTransfer_min,{'numeric'},{'scalar','finite','>=',30});
validateattributes(cfg.sunlightRpoMaxClosing_min,{'numeric'},{'scalar','finite','>=',5});
validateattributes(cfg.sunlightRpoMaxFinal_min,{'numeric'},{'scalar','finite','>=',5});
validateattributes(cfg.captureActive_min,{'numeric'},{'scalar','real'});
if ~isnan(cfg.captureActive_min)
    validateattributes(cfg.captureActive_min,{'numeric'},{'scalar','finite','nonnegative', ...
        '<=',budget.cfg.captureWait_min});
end
validateattributes(cfg.initialSoC,{'numeric'},{'vector','numel',6,'finite','>=',0.65,'<=',1});
cfg.initialSoC = cfg.initialSoC(:)';
validateattributes(cfg.holdErrorLVLH,{'numeric'},{'vector','numel',6,'finite','nonnegative'});
validateattributes(cfg.sunRequiredFraction,{'numeric'},{'scalar','positive','<=',1});
validateattributes(cfg.journeyFraction,{'numeric'},{'scalar','nonnegative','<=',1});
for f = ["sampleStep_s","searchStep_s","maxDays","recoveryTime_s","recoveryIsp_s","dutyCycleZoom_min"]
    validateattributes(cfg.(f),{'numeric'},{'scalar','real','finite','positive'});
end
for f = ["maxWait_s","sunGuard_s","standbyAfter_min","maxHoldDrift_m","rpoHoldKeepOut_m", ...
        "assemblyHoldKeepOut_m","holdContinuationPosition_m","holdContinuationVelocity_mps", ...
        "maxRecoveryDV_mps","maxRecoverySpeed_mps","kikiPort_kW","rangoPort_kW", ...
        "atlanteTanker_min","kikiRefuel_min","safeReserve_min","postFluidTopup_min"]
    validateattributes(cfg.(f),{'numeric'},{'scalar','real','finite','nonnegative'});
end
for f = ["preloadedModules","modulesPerRetrieval"]
    validateattributes(cfg.(f),{'numeric'},{'scalar','integer','finite','nonnegative'});
end
validateattributes(cfg.taxiInitialWait_s,{'numeric'}, ...
    {'scalar','real','finite','nonnegative','<',cfg.maxDays*86400});
validateattributes(cfg.assemblyExtraHolds,{'numeric'},{'scalar','integer','nonnegative','<=',2});
validateattributes(cfg.assemblyHoldKOZFactor,{'numeric'},{'scalar','real','finite','>=',1});
validateattributes(cfg.assemblyHoldSublegMax_min,{'numeric'},{'scalar','real','finite','>=',5});
validateattributes(cfg.rpoExtraHomingHolds,{'numeric'}, ...
    {'scalar','integer','nonnegative','<=',3});
validateattributes(cfg.assemblyDepartureSearchStep_s,{'numeric'}, ...
    {'scalar','real','finite','positive'});
if ~isempty(cfg.taxiDepartureSearch_min)
    validateattributes(cfg.taxiDepartureSearch_min,{'numeric'}, ...
        {'vector','real','finite','nonnegative','<',cfg.maxDays*1440});
end
validateattributes(cfg.taxiDeparture_min,{'numeric'},{'scalar','finite','positive'});
validateattributes(cfg.taxiDryMass_kg,{'numeric'},{'scalar','real'});
if ~isnan(cfg.taxiDryMass_kg)
    validateattributes(cfg.taxiDryMass_kg,{'numeric'},{'positive','<=',budget.cfg.massTaxi_kg});
end
assert(isstruct(cfg.retrievals),'Supply retrievals as a struct array.');
if ~isempty(cfg.retrievals)
    assert(isvector(cfg.retrievals) && all(isfield(cfg.retrievals, ...
        {'moduleId','phaseAngle_deg','cargoCount'})), ...
        'Each retrieval needs moduleId, phaseAngle_deg and cargoCount.');
    ids = strings(numel(cfg.retrievals),1);
    for trip = 1:numel(cfg.retrievals)
        r = cfg.retrievals(trip);
        moduleId = string(r.moduleId);
        assert(isscalar(moduleId) && ~ismissing(moduleId) && strlength(strtrim(moduleId))>0, ...
            'Supply a nonempty moduleId for each retrieval.');
        ids(trip) = moduleId;
        validateattributes(r.phaseAngle_deg,{'numeric'},{'scalar','real','finite'});
        validateattributes(r.cargoCount,{'numeric'},{'scalar','integer','finite','positive'});
    end
    assert(numel(unique(ids))==numel(ids) && ...
        numel(unique(mod([cfg.retrievals.phaseAngle_deg],360)))==numel(ids), ...
        'Each retrieval needs a distinct module ID and epoch-zero phase angle.');
end
validateattributes(cfg.assemblyBerth_min,{'numeric'},{'scalar','finite','nonnegative'});
if ~isempty(cfg.assemblyPairStagger_min)
    if isstring(cfg.assemblyPairStagger_min) || ischar(cfg.assemblyPairStagger_min)
        cfg.assemblyPairStagger_min = string(validatestring(cfg.assemblyPairStagger_min,{'chargePlusHalfRPO'}));
    else
        validateattributes(cfg.assemblyPairStagger_min,{'numeric'},{'scalar','finite','nonnegative'});
    end
end
validateattributes(cfg.rangoChargeConnect_min,{'numeric'},{'scalar','finite','nonnegative'});
validateattributes(cfg.rangoHostCharge_min,{'numeric'},{'scalar','finite','nonnegative'});
if cfg.rangoStaysOnHost && cfg.chargeRangoAfterBatch && isempty(cfg.kikiDepartureSearch_min)
    % Budget for filling an end-of-life Rango battery from the EPS floor.
    inputsFolder = fullfile(fileparts(mfilename('fullpath')),'input');
    hardware = readtable(fullfile(inputsFolder,'hardware.csv'),'TextType','string');
    modes = readtable(fullfile(inputsFolder,"power_modes_"+cfg.cluster+".csv"),'TextType','string');
    rango = startsWith(hardware.Vehicle,"Rango");
    capacity = 0.80*hardware.Battery_kWh(rango);
    if cfg.useBatteryN1, capacity = hardware.BatteryEOLN1_kWh(rango); end
    standby = modes.Mean_W(modes.Vehicle=="Rango" & modes.Mode=="R5")/1000;
    rate = 0.85*min(cfg.rangoPort_kW-standby,hardware.ChargeC_per_h(rango).*capacity);
    assert(all(rate>0),'Kiki must supply more power than Rango draws during charging.');
    cfg.rangoHostCharge_min = max(cfg.rangoHostCharge_min, ...
        ceil(max(60*hardware.MaxDoD(rango).*capacity./rate)));
end
validateattributes(cfg.rangoInstallationsPerVisit,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(cfg.rangoWelding_min,{'numeric'},{'scalar','finite','nonnegative'});
validateattributes(cfg.rangoCooldown_min,{'numeric'},{'scalar','finite','nonnegative'});
cfg.rangoChargePolicy = string(validatestring(cfg.rangoChargePolicy,{'full','nextBatch'}));
validateattributes(cfg.rangoStandbyAllowance_min,{'numeric'},{'scalar','finite','nonnegative'});
cfg.rangoChargeTargetSoC = 1;
if cfg.rangoChargePolicy=="nextBatch"
    assert(~isempty(cfg.kikiDepartureSearch_min), ...
        'The next-batch charge policy requires a live Kiki departure search.');
    inputsFolder = fullfile(fileparts(mfilename('fullpath')),'input');
    hardware = readtable(fullfile(inputsFolder,'hardware.csv'),'TextType','string');
    modes = readtable(fullfile(inputsFolder,"power_modes_"+cfg.cluster+".csv"),'TextType','string');
    rango = startsWith(hardware.Vehicle,"Rango");
    usableCapacity = 0.80*min(hardware.Battery_kWh(rango));
    if cfg.useBatteryN1, usableCapacity = min(hardware.BatteryEOLN1_kWh(rango)); end
    duration = [cfg.kikiHandover_min;cfg.rangoAssembly_min*cfg.rangoInstallationsPerVisit; ...
        cfg.safeReserve_min;cfg.rangoStandbyAllowance_min;cfg.rangoWelding_min;cfg.rangoCooldown_min];
    [~,modeRows] = ismember(["R2";"R4";"R6";"R7";"R4e";"R4c"],modes.Mode);
    energy = sum(duration.*modes.Mean_W(modeRows))/(60*1000*0.90);
    cfg.rangoChargeTargetSoC = 1-min(hardware.MaxDoD(rango))+energy/usableCapacity;
    assert(cfg.rangoChargeTargetSoC<=1, ...
        'The requested Rango work, standby, and reserve exceed a full charge.');
end
validateattributes(cfg.assemblyVisitsPerDelivery,{'numeric'},{'scalar','integer','positive','finite'});
cfg.assemblyCharge_min = zeros(numel(cfg.assemblyModuleIndices)*cfg.assemblyVisitsPerDelivery,2);
if ~isempty(cfg.kikiDepartureSearch_min)
    validateattributes(cfg.kikiDepartureSearch_min,{'numeric'},{'vector','real','finite','nonnegative'});
    assert(cfg.rangoStaysOnHost && cfg.chargeRangoAfterBatch, ...
        'Live Kiki departure search requires the host-resident recharge sequence.');
    cfg.kikiDepartureSearch_min = unique(cfg.kikiDepartureSearch_min);
    if ~cfg.allowKikiAttachedWaits
        cfg.kikiDepartureSearch_min = 0;
    end
end
cfg.assemblyVisitLimit = inf;
cfg.kikiFollowupDelay_min = zeros(size(cfg.assemblyCharge_min,1),1);
cfg.kikiChargeByVisit_min = repmat(cfg.kikiCharge_min,size(cfg.assemblyCharge_min,1),2);
cfg.rangoHostChargeByVisit_min = repmat(cfg.rangoHostCharge_min,size(cfg.assemblyCharge_min,1),1);
cfg.rangoInitialHostChargeByVisit_min = cfg.rangoHostChargeByVisit_min;
if cfg.rangoServiceByDeadline
    assert(cfg.rangoRechargeBeforeHandover && cfg.independentKikiPorts && ...
        ~isempty(cfg.assemblyPairStagger_min), ...
        'Deadline scheduling requires independent Kiki ports, an initial pair stagger, and host recharge before handover.');
end
if cfg.rangoRechargeBeforeHandover
    assert(cfg.rangoStaysOnHost && cfg.chargeRangoAfterBatch && ~isempty(cfg.kikiDepartureSearch_min), ...
        'Recharge before handover requires the live host-service departure search.');
    assert(cfg.rangoHostCharge_min>0,'Supply a positive initial host charge duration.');
    folder = fullfile(fileparts(mfilename('fullpath')),'input');
    modes = readtable(fullfile(folder,"power_modes_"+cfg.cluster+".csv"),'TextType','string');
    cfg.rangoStandbyPower_kW = modes.Mean_W(modes.Vehicle=="Rango" & modes.Mode=="R7")/1000;
end
assert(all(ismember(cfg.assemblyPair,[1 2])) && ~isempty(cfg.assemblyPair),'Use assembly pair 1 or 2.');
ids = cfg.assemblyModuleIndices;
assert(all(isfinite(ids) & ids>=1 & ids==floor(ids) & ...
    ids<=numel(budget.assemblyRelocations.bestRecords)) && numel(unique(ids))==numel(ids), ...
    'Assembly indices must refer to unique Phase A module locations.');
end

function [edges,mid] = sampleTimes(plan,step)
edges = unique([0;(0:step:plan.stop_s)';plan.events.Start_s;plan.events.End_s; ...
    plan.links.Start_s;plan.links.End_s;plan.stop_s]);
mid = (edges(1:end-1)+edges(2:end))/2;
end

function trace = traceTable(epoch,time,names,labels,states,aspect,beta, ...
    geometry,toolbox,fraction,required,violations)
trace = table();
for v=1:numel(names)
    x = states(:,:,v)';
    trace = [trace; table(epoch+seconds(time),repmat(names(v),numel(time),1), ...
        labels(:,v),x(:,1),x(:,2),x(:,3),aspect(:,v),beta(:,v), ...
        geometry(:,v),toolbox(:,v),fraction(:,v),required(:,v),violations(:,v), ...
        'VariableNames',{'UTC','Vehicle','Activity','ECI_X_m','ECI_Y_m','ECI_Z_m', ...
        'SunAspect_deg','Beta_deg','GeometrySunFraction','ToolboxSunFraction','SunFraction', ...
        'SunRequired','SunViolation'})]; %#ok<AGROW>
end
end

function [states,sunRequired,labels] = sampledTracks(plan,time,names)
N = numel(time);
states = repmat(plan.atlante(time),1,1,numel(names));
sunRequired = false(N,numel(names));
labels = repmat("Standby",N,numel(names));
states(:,:,1) = plan.taxiPark(time);
if plan.taxiDocked
    mask = time(:)>=plan.taxiEnd_s;
    states(:,mask,1) = plan.taxiBerth(time(mask));
else
    mask = time(:)>plan.taxiEnd_s;
    states(:,mask,1) = NaN;
    labels(mask,1) = "Post-stop state open";
end
for i=1:numel(plan.paths)
    p = plan.paths{i};
    v = find(names==p.vehicle,1);
    mask = time(:)>=p.start & time(:)<p.stop;
    if any(mask)
        states(:,mask,v) = p.state(time(mask));
        sunRequired(mask,v) = p.sunRequired;
        labels(mask,v) = p.label;
    end
end
end

function [fraction,aspect,beta] = lighting(solar,t,states,cfg,Re)
fraction = zeros(numel(t),size(states,3));
aspect = nan(size(fraction));
beta = aspect;
for v=1:size(states,3)
    x=states(:,:,v);
    valid = all(isfinite(x),1);
    fraction(~valid,v)=NaN;
    [f,a,b] = FABER_environment_light(solar,t(valid),x(:,valid),cfg.aspectAxisLVLH,Re);
    fraction(valid,v)=f;
    aspect(valid,v)=a;
    beta(valid,v)=b;
end
end

function [values,intervals,diagnostic] = toolboxAudit(plan,time,names,cfg)
values = nan(numel(time),numel(names));
intervals = table();
diagnostic = "Aerospace Toolbox audit disabled.";
if ~cfg.useToolbox || isempty(time), return; end
diagnostic = "";
for v=1:numel(names)
    try
        horizon = plan.stop_s;
        open = plan.events.Start_s(plan.events.Vehicle==names(v) & plan.events.Activity=="Post-stop state open");
        if ~isempty(open), horizon=min(open); end
        if v==1 && ~plan.taxiDocked, horizon = min(horizon,plan.taxiEnd_s); end
        % Supply position samples including exact maneuver boundaries.
        sample = unique([0:cfg.sampleStep_s:horizon,horizon, ...
            plan.events.Start_s(plan.events.Start_s<horizon)', ...
            plan.events.End_s(plan.events.End_s<horizon)'])';
        if numel(sample)<2, continue; end
        s = sampledTracks(plan,sample,names);
        if (~isempty(open) || (v==1 && ~plan.taxiDocked))
            % Use the left-hand state at the last modeled endpoint.
            p = find(cellfun(@(x) x.vehicle==names(v) && x.stop==horizon,plan.paths),1,'last');
            if ~isempty(p), s(:,end,v) = plan.paths{p}.state(horizon); end
        end
        ta = cfg.epochUTC+seconds(sample);
        sc = satelliteScenario(ta(1),ta(end),cfg.sampleStep_s);
        pos = timetable(ta,s(1:3,:,v)','VariableNames',{'Position'});
        sat = satellite(sc,pos,CoordinateFrame="inertial",Name=names(v));
        ecl = eclipse(sat,IncludeLunarEclipse=false);
        [status,times] = eclipseStatus(ecl);
        values(:,v) = interp1(seconds(times(:)-cfg.epochUTC),status(:),time(:),'linear',NaN);
        intervals = [intervals;eclipseIntervals(ecl)]; %#ok<AGROW>
    catch err
        if strlength(diagnostic)==0, diagnostic=string(err.message); end
        % Missing Toolbox or ephemeris is common to all assets.
        if v==1, break; end
    end
end
if strlength(diagnostic)==0, diagnostic="Aerospace Toolbox eclipse audit completed."; end
end

function result = computedIntervals(edges,fraction,known,names,epoch)
result = table();
for v=1:numel(names)
    shadow = isfinite(known(:,v)) & fraction(:,v)<1-1e-9;
    change = diff([false;shadow;false]);
    a = find(change==1); b = find(change==-1);
    for k=1:numel(a)
        result=[result;table(names(v),epoch+seconds(edges(a(k))),epoch+seconds(edges(b(k))), ...
            (edges(b(k))-edges(a(k)))/60,min(fraction(a(k):b(k)-1,v)), ...
            'VariableNames',{'Vehicle','StartUTC','EndUTC','Duration_min','MinimumSunFraction'})]; %#ok<AGROW>
    end
end
end

function [run,summary,life,cycles,charge,histogram] = runEPS(cfg,plan,edges,fraction,aspect,names,years)
root = fileparts(mfilename('fullpath'));
h = readtable(fullfile(root,'input','hardware.csv'),'TextType','string');
b = readtable(fullfile(root,'input',"power_modes_"+cfg.cluster+".csv"),'TextType','string');
[found,order] = ismember(names,h.Vehicle);
assert(all(found),'EPS hardware table is missing a vehicle.');
h = h(order,:);
if cfg.rangoContingencyPair>0
    h.MaxDoD(cfg.rangoContingencyPair+4) = 0.80;
end
if cfg.ignoreAtlanteReserveForPlots
    % Preview can draw down to zero stored energy. Power and balance limits
    % still apply, so a depleted battery cannot supply either charger.
    h.MaxDoD(names=="Atlante") = 1;
end
c = struct('names',names,'initialSoC',cfg.initialSoC,'solarFlux_W_m2',1361, ...
    'cellEfficiency_BOL',0.32,'packing',0.85,'solarEOL',0.80,'pmadEfficiency',0.90, ...
    'batteryEOL',0.80,'maxDoD',0.35,'batteryChargeEfficiency',0.85, ...
    'batteryDischargeEfficiency',0.90,'interfaceEfficiencyAK',0.90, ...
    'interfaceEfficiencyKR',0.90,'maxActiveKikiPorts',1+cfg.independentKikiPorts,'atlanteRelocationPVFraction',0, ...
    'useBatteryN1',cfg.useBatteryN1,'pvUsesAspect',cfg.pvUsesAspect);
if ~isempty(plan.issues), cfg.journeyFraction=0; end
c.life = struct('years',years,'daysPerYear',365.25,'journeyFraction',cfg.journeyFraction, ...
    'highSoC',0.90,'binEdges_pct',[0 5 10 15 20 25 30 35 40 100], ...
    'referenceDoD',[.20 .20 .30 .30 .30 .30]);
events = plan.events;
links = plan.links;
events.Start_min=events.Start_s/60; events.End_min=events.End_s/60;
links.Start_min=links.Start_s/60; links.End_min=links.End_s/60;
fraction(~isfinite(fraction))=0;
if cfg.pvUsesAspect
    projection = max(0,cosd(aspect));
    projection(~isfinite(projection))=0;
    fraction = fraction.*projection;
    h.PointingFactor(:)=1;
end
run = FABER_environment_eps(c,h,b,events,links,edges/60,fraction);
kikiChargeLoad = b.Mean_W(b.Vehicle=="Kiki" & b.Mode=="K7")/1000;
rangoChargeLoad = b.Mean_W(b.Vehicle=="Rango" & b.Mode=="R5c")/1000;
rangoTransportLoad = b.Mean_W(b.Vehicle=="Rango" & b.Mode=="R8")/1000;
run.assemblyChargeNet_kW = [cfg.kikiPort_kW-kikiChargeLoad- ...
    cfg.retainRangoForRelocations*rangoTransportLoad/c.interfaceEfficiencyKR, ...
    cfg.rangoPort_kW-rangoChargeLoad];
served = sum(run.served.*run.dt_h,1);
unserved = sum(run.unserved.*run.dt_h,1);
missing = sum(run.missingLink.*run.dt_h,1);
families = ["Taxi","Atlante","Kiki","Kiki","Rango","Rango"];
safeModes = ["T8","A6","K9","K9","R6","R6"];
reserve = zeros(1,numel(names));
for v=1:numel(names)
    safeLoad = b.Mean_W(b.Vehicle==families(v) & b.Mode==safeModes(v))/1000;
    reserve(v) = safeLoad*cfg.safeReserve_min/60/c.batteryDischargeEfficiency;
end
if cfg.ignoreAtlanteReserveForPlots, reserve(names=="Atlante") = 0; end
run.safeReserve_kWh = reserve;
run.installedCapacity_kWh = h.Battery_kWh';
reserveMargin = min(min(run.E(1:end-1,:),run.E(2:end,:))-run.floorEnergy,[],1)-reserve;
summary = table(names',min(run.soc,[],1)',run.soc(end,:)',sum(run.pv.*run.dt_h,1)', ...
    served',unserved',missing',reserveMargin',(unserved<1e-7 & missing<1e-7 & reserveMargin>=-1e-7)', ...
    'VariableNames',{'Vehicle','MinSoC_pct','EndSoC_pct','SolarEnergy_kWh', ...
        'ServedEnergy_kWh','UnservedEnergy_kWh','MissingCharge_kWh','MinReserveMargin_kWh','Pass'});
summary.EndTargetSoC_pct = repmat(100*cfg.chargeTargetSoC,numel(names),1);
summary.EndTargetPass = summary.EndSoC_pct>=summary.EndTargetSoC_pct-1e-7;
if nargout<3, return; end
mid = (edges(1:end-1)+edges(2:end))/2;
charge = links(links.Kind=="Charge",{'Sender','Receiver','Start_s','End_s','Received_kW'});
charge.Requested_kWh = zeros(height(charge),1); charge.Delivered_kWh = charge.Requested_kWh;
charge.StartSoC_pct = charge.Requested_kWh; charge.EndSoC_pct = charge.Requested_kWh;
charge.TargetSoC_pct = repmat(100*cfg.chargeTargetSoC,height(charge),1);
hostLink = cfg.chargeRangoAfterBatch & startsWith(charge.Sender,"Kiki") & ...
    startsWith(charge.Receiver,"Rango");
charge.TargetSoC_pct(hostLink) = 100*cfg.rangoChargeTargetSoC;
if cfg.rangoRechargeBeforeHandover
    for visit = 1:height(plan.assemblySorties)
        sortie = plan.assemblySorties(visit,:);
        firstHostCharge = find(hostLink & charge.Receiver=="Rango "+sortie.Pair & ...
            charge.Start_s>=sortie.LoadStart_s & charge.End_s<=sortie.BerthEnd_s,1);
        if ~isempty(firstHostCharge), charge.TargetSoC_pct(firstHostCharge) = 100; end
    end
end
charge.TargetShortfall_kWh = charge.Requested_kWh;
charge.BatteryEnergyGained_kWh = charge.Requested_kWh;
charge.AdditionalChargeAtRatedPort_min = nan(height(charge),1);
for i=1:height(charge)
    j = find(names==charge.Receiver(i),1);
    a = find(edges==charge.Start_s(i),1);
    z = find(edges==charge.End_s(i),1);
    keep = mid>=charge.Start_s(i) & mid<charge.End_s(i);
    charge.Requested_kWh(i) = charge.Received_kW(i)*(charge.End_s(i)-charge.Start_s(i))/3600;
    charge.Delivered_kWh(i) = sum(run.rx(keep,j).*run.dt_h(keep));
    charge.StartSoC_pct(i) = run.soc(a,j);
    charge.EndSoC_pct(i) = run.soc(z,j);
    charge.BatteryEnergyGained_kWh(i) = run.E(z,j)-run.E(a,j);
    charge.TargetShortfall_kWh(i) = max(0,charge.TargetSoC_pct(i)/100*run.EOL(j)-run.E(z,j));
    net = max(0,charge.Received_kW(i)-mean(run.own(keep,j)));
    rate = c.batteryChargeEfficiency*min(net,h.ChargeC_per_h(j)*run.EOL(j));
    if charge.TargetShortfall_kWh(i)==0
        charge.AdditionalChargeAtRatedPort_min(i) = 0;
    elseif rate>0
        charge.AdditionalChargeAtRatedPort_min(i) = 60*charge.TargetShortfall_kWh(i)/rate;
    end
end
charge.Duration_min = (charge.End_s-charge.Start_s)/60;
charge = withUTC(charge,cfg.epochUTC);
[life,cycles,histogram] = eps_battery_lifetime(c,h,run,"Environment timeline",all(summary.Pass));
end

function events = eventLighting(events,cfg,edges,names,fraction,aspect)
events = withUTC(events,cfg.epochUTC);
dt = diff(edges)/60;
mid = (edges(1:end-1)+edges(2:end))/2;
N = height(events);
events.Sunlight_min = zeros(N,1);
events.Eclipse_min = zeros(N,1);
events.MinSunAspect_deg = nan(N,1);
events.MaxSunAspect_deg = nan(N,1);
for i=1:N
    v = find(names==events.Vehicle(i),1);
    k = mid>=events.Start_s(i) & mid<events.End_s(i);
    f = fraction(k,v);
    d = dt(k);
    events.Sunlight_min(i) = sum(d(f>=1-1e-9));
    events.Eclipse_min(i) = sum(d(f<1-1e-9));
    angles = aspect(k,v);
    if any(isfinite(angles))
        events.MinSunAspect_deg(i) = min(angles,[],'omitnan');
        events.MaxSunAspect_deg(i) = max(angles,[],'omitnan');
    end
end
end

function summary = dutyCycle(run,names,fraction)
summary = table();
for v=1:numel(names)
    for mode = unique(run.mode(:,v),'stable')'
        k = run.mode(:,v)==mode;
        h = run.dt_h(k);
        light = fraction(k,v);
        summary = [summary;table(names(v),mode,sum(h),sum(h(light>=1-1e-9)), ...
            sum(h(light<1-1e-9)),sum(h.*run.own(k,v)),sum(h.*run.pv(k,v)), ...
            sum(h.*run.batOut(k,v)),sum(h.*run.batIn(k,v)), ...
            sum(h.*run.unserved(k,v)),max(run.peak(k,v)), ...
            'VariableNames',{'Vehicle','Mode','Duration_h','Sunlight_h','Eclipse_h', ...
            'OwnLoad_kWh','SolarEnergy_kWh','BatteryOut_kWh','BatteryIn_kWh','Unserved_kWh','PeakModeLoad_kW'})]; %#ok<AGROW>
    end
end
end

function t = withUTC(t,epoch)
t.StartUTC = epoch+seconds(t.Start_s);
t.EndUTC = epoch+seconds(t.End_s);
end

function t = retrievalUTC(t,epoch)
for label = ["Start","Departure","Capture","Handover"]
    t.(label+"UTC") = epoch+seconds(t.(label+"_s"));
end
end

function saveOutputs(out)
folder = out.options.outputFolder;
if ~isfolder(folder), mkdir(folder); end
fields = ["events","links","holds","openItems","lightingTrace","lightingSummary", ...
    "eclipseIntervals","toolboxEclipseIntervals","gmatEclipseIntervals","referenceEvents","referenceLightingTrace", ...
    "epsSummary","dutyCycle", ...
    "chargeSummary","batteryLifetime","batteryCycles","batteryHistogram", ...
    "retrievalSummary","referenceRetrievalSummary","assemblySorties","assemblyHoldPoints","kikiDepartureTrials", ...
    "rangoRechargeIntervals","rangoMissedCharge"];
for f=fields
    if width(out.(f))>0
        writetable(out.(f),fullfile(folder,"Environment_"+f+".csv"));
    end
end
if isempty(out.figures) || ~out.options.exportPNG
    return;
end
% Copy each tab into a hidden figure for a separate PNG export.
exportFigure = figure('Visible','off','WindowStyle','normal','Position',[100 100 960 680]);
cleanup = onCleanup(@() delete(exportFigure)); %#ok<NASGU>
theme(exportFigure,'light');
for f = out.figureTabs(:)'
    clf(exportFigure);
    axesAndLegend = [findobj(f,'Type','axes');findobj(f,'Type','legend')];
    copyobj(axesAndLegend,exportFigure);
    exportgraphics(exportFigure,fullfile(folder,string(f.Tag)+".png"),'Resolution',150);
end
end
