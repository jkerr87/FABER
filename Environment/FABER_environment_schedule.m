function plan = FABER_environment_schedule(budget,cfg,solar,mu,Re,enforce)
% Replay the selected Phase A paths, moving operations to consecutive sunlight.
% Times are seconds after the UTC epoch. Subphases use the original LVLH paths.
phase = budget.cfg;
baseline = budget.outboundLambert;
origin = baseline.departureEpoch_s;
captureActive_s = phase.captureWait_min*60;
if isfinite(cfg.captureActive_min), captureActive_s = cfg.captureActive_min*60; end
atlante = @(t) FABER_environment_circular(mu,baseline.atlanteDepartureECI,t);
module = @(t) FABER_environment_circular(mu,baseline.moduleDepartureECI,t);
park = @(t) fixedLVLH(atlante,t,phase.taxiParkingDepartureState);
events = table(strings(0,1),strings(0,1),strings(0,1),zeros(0,1),zeros(0,1), ...
    false(0,1),zeros(0,1),zeros(0,1),'VariableNames', ...
    {'Vehicle','Activity','Mode','Start_s','End_s','SunRequired','DeltaV_mps','Retrieval'});
links = table(strings(0,1),strings(0,1),zeros(0,1),zeros(0,1),zeros(0,1),strings(0,1), ...
    'VariableNames',{'Sender','Receiver','Start_s','End_s','Received_kW','Kind'});
issues = table(strings(0,1),strings(0,1),zeros(0,1),strings(0,1), ...
    'VariableNames',{'Vehicle','Activity','Epoch_s','Reason'});
holds = table(strings(0,1),strings(0,1),zeros(0,1),zeros(0,1),zeros(0,1), ...
    zeros(0,1),false(0,1),'VariableNames', ...
    {'Vehicle','BeforeActivity','Start_s','End_s','MaxDrift_m','MinClearance_m','Passed'});
paths = cell(0,1);
away = {zeros(0,2),zeros(0,2)};
recoveryDV = 0;
idx = budget.RPO_MC.SelectedCycle;
if isfinite(idx)
    record = budget.RPO_MC.records{idx,1};
else
    record = [];
end
explicit = ~isempty(cfg.retrievals);
retrievals = cfg.retrievals;
if ~explicit
    retrievals = struct('moduleId',"Module 1",'phaseAngle_deg',phase.phaseAngle_deg, ...
        'cargoCount',cfg.modulesPerRetrieval);
end

retrievalSummary = table((1:numel(retrievals))',reshape(string({retrievals.moduleId}),[],1), ...
    reshape([retrievals.phaseAngle_deg],[],1),reshape([retrievals.cargoCount],[],1), ...
    'VariableNames',{'Retrieval','Module','PhaseAngle_deg','CargoCount'});
for name = ["Start_s","Departure_s","Capture_s","Handover_s","StartMass_kg", ...
        "CapturedMass_kg","EndMass_kg","Propellant_kg","DeltaV_mps"]
    retrievalSummary.(name) = nan(height(retrievalSummary),1);
end
retrievalSummary.Status = repmat("Pending",height(retrievalSummary),1);
retrievalArcs = cell(numel(retrievals),2);
activeTrip = 0;
clientChief = module;
t = 0;
mass = phase.massTaxi_kg;
taxiDocked = false;
taxiBerth = park;
returnPlan = [];
moduleState = baseline.moduleDepartureECI;
moduleRate = sqrt(mu/norm(moduleState(1:3))^3);
for trip = 1:numel(retrievals)
    activeTrip = trip;
    initial = module((retrievals(trip).phaseAngle_deg-phase.phaseAngle_deg)*pi/180/moduleRate);
    clientChief = @(q) FABER_environment_circular(mu,initial,q);
    retrievalSummary.Start_s(trip) = t;
    retrievalSummary.StartMass_kg(trip) = mass;
    retrievalSummary.Status(trip) = "Blocked";

    departureState = park(t);
    if trip==1 && enforce && cfg.taxiInitialWait_s>0
        [t,departureState,ok] = waitAtParking(t,cfg.taxiInitialWait_s);
        if ~ok, break; end
    end
    if trip>1
        [t,mass,ok,departureState] = leaveBerth(t,mass,record.ATLANTE.terminalLVLH);
        if ~ok, break; end
        taxiDocked = false;
    end

    outbound = baseline;
    if t>0 || (explicit && retrievals(trip).phaseAngle_deg~=phase.phaseAngle_deg)
        outbound = targetModule(t,clientChief,departureState);
    end
    if isempty(outbound)
        block("Taxi","Outbound Lambert",t,"No arc passed the outbound perigee and endpoint checks.");
        break;
    end

    retrievalArcs{trip,1} = outbound;
    [t,endMass,berth,returnPlan] = retrieve(outbound,clientChief,t,mass,explicit);
    retrievalArcs{trip,2} = returnPlan;
    taxiDocked = isfinite(endMass);
    if ~taxiDocked, break; end

    taxiBerth = berth;
    retrievalSummary.Handover_s(trip) = t;
    retrievalSummary.EndMass_kg(trip) = endMass;
    retrievalSummary.Propellant_kg(trip) = retrievalSummary.StartMass_kg(trip)-endMass;
    retrievalSummary.Status(trip) = "Delivered";
    mass = endMass;
end
for trip = 1:height(retrievalSummary)
    if isfinite(retrievalSummary.Start_s(trip))
        retrievalSummary.DeltaV_mps(trip) = sum(events.DeltaV_mps(events.Retrieval==trip));
    end
end
activeTrip = 0;
taxiEnd = t;
delivered = retrievalSummary(retrievalSummary.Status=="Delivered",:);
allDelivered = height(delivered)==height(retrievalSummary);

% Use the Phase A loaded and unloaded paths for each pair.
indices = repelem(cfg.assemblyModuleIndices(:)',cfg.assemblyVisitsPerDelivery);
allIndices = indices;
indices = indices(1:min(numel(indices),cfg.assemblyVisitLimit));
visitOrder = 1:numel(indices);
if ~isempty(cfg.assemblyVisitOrder)
    visitOrder = cfg.assemblyVisitOrder;
end
completed = zeros(0,1);
assemblyHoldPoints = table(strings(0,1),strings(0,1),zeros(0,1),zeros(0,1), ...
    zeros(0,1),zeros(0,1),zeros(0,1),'VariableNames', ...
    {'Vehicle','Relocation','Gate','Radial_m','AlongTrack_m','CrossTrack_m','Arrival_s'});
safeStops = cell(0,1);
assemblyHoldKOZ = max([30,cfg.assemblyHoldKeepOut_m, ...
    cfg.assemblyHoldKOZFactor*budget.RPO_MC.cfg.KOZ_m]);
sorties = table('Size',[0 9],'VariableTypes',repmat("double",1,9), ...
    'VariableNames',{'Queue','ModuleIndex','Pair','LoadStart_s','BerthEnd_s', ...
    'FirstDeparture_s','MeanOneWayRPO_min','StaggerCharge_min','RequestedPairStagger_min'});
assemblyTime = 0;
deploymentAt = inf(2,1);
hostWorkEnd = nan(2,1);
atlanteChargeReservations = zeros(0,2);
hostState = cell(2,1);
hostRecord = cell(2,1);
kikiBerthTime = zeros(2,1);
pairReady = zeros(2,1);
parallelPairs = ~isempty(cfg.assemblyPairStagger_min);
previousDeparture = 0;
previousMeanRPO_min = 0;
previousFullCharge_min = 0;
deliveries = cfg.preloadedModules+cumsum(delivered.CargoCount);
stagedBatch = nan(2,1);
for job=visitOrder
    moduleIndex = indices(job);
    cargoBatch = ceil(job/cfg.assemblyVisitsPerDelivery);
    pairOrder = 1+mod(job-1,numel(cfg.assemblyPair));
    pair = cfg.assemblyPair(pairOrder);
    rpoDurations = [];
    stagger_min = 0;
    if parallelPairs
        assemblyTime = pairReady(pair);
        if pairOrder>1 && (~cfg.rangoServiceByDeadline || job<=numel(cfg.assemblyPair))
            stagger_min = cfg.assemblyPairStagger_min;
            if isstring(stagger_min)
                stagger_min = previousFullCharge_min+0.5*previousMeanRPO_min;
            end
            earliestLoad = previousDeparture+60*(stagger_min-cfg.kikiLoad_min);
            assemblyTime = max(assemblyTime,earliestLoad);
        end
    end
    kiki = "Kiki "+pair; rango = "Rango "+pair;
    r = budget.assemblyRelocations.bestRecords{moduleIndex};
    if cargoBatch>cfg.preloadedModules
        delivery = find(deliveries>=cargoBatch,1);
        if isempty(delivery)
            block(kiki,"Assembly relocation "+moduleIndex,max(assemblyTime,taxiEnd), ...
                "Cargo has not been handed over.");
            break;
        end
        assemblyTime = max(assemblyTime,delivered.Handover_s(delivery));
        if job<=numel(cfg.assemblyPair)
            % Release the initial assembly campaign later, before loading.
            assemblyTime = max(assemblyTime,delivered.Handover_s(delivery)+60*cfg.kikiStartShift_min);
        end
    end
    if isempty(r)
        block(kiki,"Assembly relocation "+moduleIndex,assemblyTime,"Phase A found no feasible round trip.");
        break;
    end
    resident = cfg.rangoStaysOnHost && isfinite(deploymentAt(pair));
    if resident
        % Later boxes use this pair's original host berth, where Rango waits.
        r = hostRecord{pair};
    end
    tag = "Assembly "+moduleIndex;
    home = @(q) fixedLVLH(atlante,q,[r.outbound.source_m(:);zeros(3,1)]);
    site = @(q) fixedLVLH(atlante,q,[r.outbound.target_m(:);zeros(3,1)]);
    % The previous shuttle left this carrier batch at the host after charging.
    usesStagedBox = cfg.rangoServiceByDeadline && resident && stagedBatch(pair)==cargoBatch;
    loadStart = assemblyTime;
    if ~usesStagedBox
        if cfg.chargeAsNeeded
            minutes = cfg.assemblyCharge_min(job,:);
            chargeStart = assemblyTime;
            if cfg.rangoStaysOnHost
                minutes(2) = 0;
                chargeStart = kikiBerthTime(pair);
            end
            [charged,ok] = prepareCharge(kiki,rango,tag,chargeStart,home,minutes);
            assemblyTime = max(assemblyTime,charged);
            if ~ok, break; end
        end
        loadStart = assemblyTime;
        [assemblyTime,ok] = operation(kiki,tag+" load cargo","K3",assemblyTime,cfg.kikiLoad_min*60,home,tag,false,true);
        if ~ok, break; end
        firstPath = numel(paths)+1;
        if parallelPairs
            hostReady = max([0;hostWorkEnd(pair)],[],'omitnan');
        else
            hostReady = max([0;hostWorkEnd(isfinite(hostWorkEnd))]);
        end
        [assemblyTime,ok,departure] = reservedRelocation(kiki,tag+" loaded","K4l", ...
            r.outbound,assemblyTime,hostReady);
        if ~ok
            rememberAttachedStop(kiki,rango,assemblyTime,home,tag,"Atlante","R8");
            break;
        end
        previousDeparture = departure;
        rpoDurations(end+1) = assemblyTime-departure;
        away{pair}(end+1,:) = [departure Inf];
        if (cfg.retainRangoForRelocations || cfg.rangoStaysOnHost) && ~resident
            carryRango(firstPath,rango,tag+" retained delivery");
            [assemblyTime,ok] = rangoTransfer(kiki,rango,tag+" deploy Rango",assemblyTime,site,tag,"R8");
            if ~ok
                rememberAttachedStop(kiki,rango,assemblyTime,site,tag,"assembly site","R8");
                break;
            end
            if cfg.rangoStaysOnHost
                deploymentAt(pair) = assemblyTime;
                hostWorkEnd(pair) = assemblyTime;
                hostRecord{pair} = r;
                hostState{pair} = site;
            end
        end
        if resident
            append(rango,"Rango attached standby on host","R7",hostWorkEnd(pair),assemblyTime,false,site,tag,0);
            if ~cfg.chargeRangoAfterBatch
                assemblyTime = hostRecharge(kiki,rango,assemblyTime,site,tag);
            end
            hostWorkEnd(pair) = assemblyTime;
        elseif ~cfg.chargeAsNeeded && ~cfg.rangoStaysOnHost
            [assemblyTime,ok] = operation(kiki,tag+" charge Rango","K6",assemblyTime, ...
                cfg.rangoCharge_min*60,site,tag,false,true);
            if ~ok
                rememberAttachedStop(kiki,rango,assemblyTime,site,tag,"assembly site","R7");
                break;
            end
            if cfg.rangoCharge_min>0
                chargeStart = assemblyTime-cfg.rangoCharge_min*60;
                append(rango,tag+" receive charge","R5",chargeStart,assemblyTime,false,site,tag,0);
                addLink(kiki,rango,chargeStart,assemblyTime,cfg.rangoPort_kW);
            end
        end
        if cfg.rangoRechargeBeforeHandover
            assemblyTime = hostRecharge(kiki,rango,assemblyTime,site,tag,cfg.rangoInitialHostChargeByVisit_min(job));
            hostWorkEnd(pair) = assemblyTime;
        end
        handoverStart = assemblyTime;
        [assemblyTime,ok] = operation(kiki,tag+" handover to Rango","K5",assemblyTime, ...
            cfg.kikiHandover_min*60,site,tag,true,true);
        if ~ok
            rememberAttachedStop(kiki,rango,assemblyTime,site,tag,"assembly site","R7");
            break;
        end
        if cfg.kikiHandover_min>0
            serviceStart = assemblyTime-cfg.kikiHandover_min*60;
            if serviceStart>handoverStart
                append(rango,"Attached wait at assembly site before "+tag+" handover", ...
                    "R7",handoverStart,serviceStart,false,site,tag,0);
                if cfg.rangoRechargeBeforeHandover
                    addLink(kiki,rango,handoverStart,serviceStart,cfg.rangoStandbyPower_kW,"Docked support");
                end
            end
            append(rango,tag+" receive cargo","R2",assemblyTime-cfg.kikiHandover_min*60, ...
                assemblyTime,true,site,tag,0);
        elseif assemblyTime>handoverStart
            error('Unexpected zero-duration handover delay.');
        end
        [workEnd,ok] = assembleBatch(rango,tag,assemblyTime,site);
        if ~ok
            rememberAttachedStop(kiki,rango,workEnd,site,tag,"assembly site","R7");
            break;
        end
        if cfg.rangoStaysOnHost
            hostWorkEnd(pair) = workEnd;
        elseif cfg.retainRangoForRelocations
            append(kiki,tag+" attached standby during installation","K11",assemblyTime,workEnd,false,site,tag,0);
            [assemblyTime,ok] = rangoTransfer(kiki,rango,tag+" recover Rango",workEnd,site,tag,"R7");
            if ~ok
                rememberAttachedStop(kiki,rango,assemblyTime,site,tag,"assembly site","R7");
                break;
            end
        end
        % Without the retained pair assumption, Kiki can return during installation.
        firstPath = numel(paths)+1;
        [assemblyTime,ok,returnDeparture] = reservedRelocation(kiki,tag+" unloaded","K4e",r.returnTrip,assemblyTime);
        if ~ok
            rememberAttachedStop(kiki,rango,assemblyTime,site,tag,"assembly site","R8");
            break;
        end
        if cfg.retainRangoForRelocations && ~cfg.rangoStaysOnHost
            carryRango(firstPath,rango,tag+" retained return");
        end
        rpoDurations(end+1) = assemblyTime-returnDeparture;
        if cfg.chargeAsNeeded
            berthArrival = assemblyTime;
            [assemblyTime,ok] = operation(kiki,tag+" connect at Atlante","K2",assemblyTime, ...
                cfg.assemblyBerth_min*60,home,tag,false,true);
            if ~ok
                rememberAttachedStop(kiki,rango,berthArrival,home,tag,"Atlante","R8");
                break;
            end
            if cfg.retainRangoForRelocations && ~cfg.rangoStaysOnHost && assemblyTime>berthArrival
                append(rango,tag+" retained at Atlante berth","R8",berthArrival,assemblyTime,false,home,tag,0);
            end
        end
        away{pair}(end,2) = assemblyTime;
        kikiBerthTime(pair) = assemblyTime;
    else
        workEnd = hostWorkEnd(pair);
    end
    if cfg.rangoStaysOnHost && cfg.chargeRangoAfterBatch
        nextJob = job+numel(cfg.assemblyPair);
        hasNextBox = nextJob<=numel(allIndices) && ceil(nextJob/cfg.assemblyVisitsPerDelivery)==cargoBatch;
        deliverBox = ~cfg.rangoServiceByDeadline || hasNextBox;
        follow = tag+" next box";
        if ~deliverBox, follow = tag+" recharge shuttle"; end
        if ~usesStagedBox && (cfg.allowEarlyKikiTopup || cfg.kikiChargeAfterEveryRoundTrip)
            [assemblyTime,ok] = prepareCharge(kiki,rango,follow,assemblyTime,home, ...
                [cfg.kikiChargeByVisit_min(job,1) 0]);
            if ~ok, break; end
        end
        delay = cfg.kikiFollowupDelay_min(job)*60;
        if delay>0
            [assemblyTime,ok] = operation(kiki,"At Atlante awaiting shuttle window","KB", ...
                assemblyTime,delay,home,tag,false,true);
            if ~ok, break; end
        end
        outboundMode = "K4e";
        outboundLabel = follow+" empty outbound";
        if deliverBox
            [assemblyTime,ok] = operation(kiki,follow+" load cargo","K3",assemblyTime, ...
                cfg.kikiLoad_min*60,home,tag,false,true);
            if ~ok, break; end
            outboundMode = "K4l";
            outboundLabel = follow+" loaded";
        end
        [assemblyTime,ok,departure] = reservedRelocation(kiki,outboundLabel,outboundMode, ...
            r.outbound,assemblyTime,workEnd);
        if ~ok
            rememberAttachedStop(kiki,rango,assemblyTime,home,tag,"Atlante","R7");
            break;
        end
        if usesStagedBox, previousDeparture = departure; end
        rpoDurations(end+1) = assemblyTime-departure;
        away{pair}(end+1,:) = [departure Inf];
        append(rango,"Rango attached standby on host","R7",workEnd,assemblyTime,false,site,tag,0);
        assemblyTime = hostRecharge(kiki,rango,assemblyTime,site,tag,cfg.rangoHostChargeByVisit_min(job));
        hostWorkEnd(pair) = assemblyTime;
        if deliverBox
            [assemblyTime,ok] = operation(kiki,follow+" handover to Rango","K5",assemblyTime, ...
                cfg.kikiHandover_min*60,site,tag,true,true);
            if ~ok, break; end
            receiveStart = assemblyTime-cfg.kikiHandover_min*60;
            if receiveStart>hostWorkEnd(pair)
                append(rango,"Attached wait before "+follow+" receive cargo","R7", ...
                    hostWorkEnd(pair),receiveStart,false,site,tag,0);
                if cfg.rangoRechargeBeforeHandover
                    addLink(kiki,rango,hostWorkEnd(pair),receiveStart,cfg.rangoStandbyPower_kW,"Docked support");
                end
            end
            append(rango,follow+" receive cargo","R2",receiveStart,assemblyTime,true,site,tag,0);
            hostWorkEnd(pair) = assemblyTime;
        end
        if cfg.rangoServiceByDeadline && hasNextBox
            [hostWorkEnd(pair),ok] = assembleBatch(rango,tag,assemblyTime,site);
            if ~ok, break; end
            stagedBatch(pair) = cargoBatch;
        end
        [assemblyTime,ok,returnDeparture] = reservedRelocation(kiki,follow+" unloaded","K4e",r.returnTrip,assemblyTime);
        if ~ok
            rememberAttachedStop(kiki,rango,assemblyTime,site,tag,"assembly site","R7");
            break;
        end
        rpoDurations(end+1) = assemblyTime-returnDeparture;
        [assemblyTime,ok] = operation(kiki,follow+" connect at Atlante","K2",assemblyTime, ...
            cfg.assemblyBerth_min*60,home,tag,false,true);
        if ~ok, break; end
        away{pair}(end,2) = assemblyTime;
        kikiBerthTime(pair) = assemblyTime;
    end
    previousMeanRPO_min = mean(rpoDurations)/60;
    previousFullCharge_min = cfg.kikiCharge_min;
    if cfg.kikiChargeAfterEveryRoundTrip
        previousFullCharge_min = max(cfg.kikiChargeByVisit_min(job,:));
    end
    sorties(end+1,:) = {job,moduleIndex,pair,loadStart,assemblyTime, ...
        previousDeparture,previousMeanRPO_min,previousFullCharge_min,stagger_min};
    if cfg.chargeAsNeeded && (cfg.kikiChargeAfterEveryRoundTrip || ...
            (cfg.rangoStaysOnHost && cfg.chargeRangoAfterBatch && ~cfg.allowEarlyKikiTopup))
        [assemblyTime,ok] = prepareCharge(kiki,rango,tag,assemblyTime,home, ...
            [cfg.kikiChargeByVisit_min(job,2) 0]);
        if ~ok, break; end
        kikiBerthTime(pair) = assemblyTime;
    end
    if ~cfg.chargeAsNeeded
        [assemblyTime,ok] = prepareCharge(kiki,rango,tag,assemblyTime,home,[cfg.kikiCharge_min 0]);
        if ~ok, break; end
    end
    if ~cfg.rangoStaysOnHost
        assemblyTime = max(assemblyTime,workEnd);
    end
    pairReady(pair) = assemblyTime;
    completed(end+1,1) = moduleIndex; %#ok<AGROW>
end
stop = max([taxiEnd,assemblyTime,events.End_s']);
if cfg.includeRefueling
    if allDelivered && numel(completed)==numel(indices)
        t = stop;
        dock = @(q) fixedLVLH(atlante,q,[0;0;0;0;0;0]);
        berthTime = 5.42*60;
        [t,ok] = operation("Taxi","Refuel berth","T9b",t,berthTime,taxiBerth,"Service",true,true);
        if ok
            a = t; t = t+cfg.taxiRefuel_min*60-2*berthTime;
            append("Taxi","Taxi refuel","T9",a,t,false,taxiBerth,"Service",0);
            append("Atlante","Supply Taxi propellant","A4",a,t,false,dock,"Service",0);
            [t,ok] = operation("Taxi","Refuel release","T9b",t,berthTime,taxiBerth,"Service",true,true);
        end
        if ok
            t = postFluidTopup(t,dock);
            a=t; t=t+cfg.atlanteTanker_min*60;
            append("Atlante","External tanker","A4",a,t,false,dock,"Service",0);
            t = postFluidTopup(t,dock);
            for pair=unique(cfg.assemblyPair(1:min(numel(indices),numel(cfg.assemblyPair))))
                a=t; t=t+cfg.kikiRefuel_min*60;
                append("Kiki "+pair,"Kiki refuel","K8",a,t,false,dock,"Service",0);
                append("Atlante","Supply Kiki "+pair+" propellant","A4",a,t,false,dock,"Service",0);
                t = postFluidTopup(t,dock);
            end
        end
        stop = max(stop,t);
    else
        block("Atlante","Refueling sequence",stop,"Refueling awaits completed retrieval and assembly operations.");
    end
end
stop = stop+cfg.standbyAfter_min*60;
for pair = find(isfinite(deploymentAt))'
    if stop>hostWorkEnd(pair)
        append("Rango "+pair,"Rango attached standby on host","R7",hostWorkEnd(pair),stop, ...
            false,hostState{pair},"Assembly host",0);
    end
end
if stop==0
    % Retain one EPS interval when the first departure is blocked at epoch.
    stop = min(cfg.sampleStep_s,cfg.maxDays*86400);
end
if ~taxiDocked && stop>taxiEnd
    append("Taxi","Post-stop state open","T8",taxiEnd,stop,false, ...
        @(q) nan(6,numel(q)),"Open",0);
end
knownStops = strings(0,1);
for j=1:numel(safeStops)
    held = safeStops{j};
    knownStops(end+1,1) = held.kiki; %#ok<AGROW>
    if cfg.retainRangoForRelocations
        knownStops(end+1,1) = held.rango; %#ok<AGROW>
    end
    if stop>held.t
        label = "Attached wait at "+held.location+" after "+held.tag;
        append(held.kiki,label,"K11",held.t,stop,false,held.state,held.tag,0);
        if cfg.retainRangoForRelocations && ~cfg.rangoStaysOnHost
            append(held.rango,label,held.rangoMode,held.t,stop,false,held.state,held.tag,0);
        end
    end
end
for v = unique(issues.Vehicle(startsWith(issues.Vehicle,"Kiki") | startsWith(issues.Vehicle,"Rango")))'
    if any(knownStops==v), continue; end
    a = min(issues.Epoch_s(issues.Vehicle==v));
    if stop>a
        mode = "K9";
        if startsWith(v,"Rango"), mode="R6"; end
        append(v,"Post-stop state open",mode,a,stop,false,@(q) nan(6,numel(q)),"Open",0);
    end
end
if cfg.dockedPairSupport, dockedPower(stop); end
assert(stop<=cfg.maxDays*86400,'Study exceeds the configured solar ephemeris horizon.');
taxiEvents = sortrows(events(events.Vehicle=="Taxi" & events.End_s>events.Start_s,:),'Start_s');
assert(all(taxiEvents.Start_s(2:end)>=taxiEvents.End_s(1:end-1)-1e-6), ...
    'FABER:TaxiEventOverlap','Taxi activities overlap in the schedule used for EPS dispatch.');
plan = struct('events',sortrows(events,'Start_s'),'links',links,'holds',holds, ...
    'issues',issues,'paths',{paths},'stop_s',stop,'atlante',atlante,'taxiPark',park, ...
    'taxiEnd_s',taxiEnd,'taxiDocked',taxiDocked,'taxiBerth',taxiBerth,'completedModules',completed,'assemblySorties',sorties,'assemblyHoldPoints',assemblyHoldPoints, ...
    'returnLambert',returnPlan,'recoveryDV_mps',recoveryDV,'assemblyHoldKOZ_m',assemblyHoldKOZ, ...
    'retrievalSummary',retrievalSummary,'retrievalArcs',{retrievalArcs});

    function [workEnd,ok] = assembleBatch(rango,tag,start,site)
        ok = true;
        workEnd = start;
        for piece = 1:cfg.rangoInstallationsPerVisit
            [workEnd,ok] = operation(rango,tag+" installation "+piece,"R4",workEnd, ...
                cfg.rangoAssembly_min*60,site,tag,cfg.installationRequiresSun,true);
            if ~ok, break; end
        end
        if ok && cfg.rangoWelding_min>0
            [workEnd,ok] = operation(rango,tag+" welding","R4e",workEnd, ...
                cfg.rangoWelding_min*60,site,tag,cfg.installationRequiresSun,true);
        end
        if ok && cfg.rangoCooldown_min>0
            [workEnd,ok] = operation(rango,tag+" weld cooldown","R4c",workEnd, ...
                cfg.rangoCooldown_min*60,site,tag,false,true);
        end
    end

    function [finish,state,ok] = waitAtParking(time,dt)
        x0 = phase.taxiParkingDepartureState(:);
        chief = atlante(time);
        n = sqrt(mu/norm(chief(1:3))^3);
        hazards = obstacle([0;0;0],cfg.rpoHoldKeepOut_m,cfg.atlanteHoldGeometry);
        [drift,relative] = holdScreen(x0,dt,n,hazards);
        ok = drift.ok;
        finish = time;
        state = [];
        label = "Parking hold before outbound Lambert";
        holds(end+1,:) = {"Taxi",label,time,time+dt,drift.maxDrift,drift.clearance,ok};
        if ~ok
            block("Taxi",label,time,"Retimed departure requires a parking wait that fails drift or clearance.");
            return;
        end
        finish = time+dt;
        path = @(q) FABER_environment_eci(atlante(q),hcwStates(x0,q-time,n));
        state = FABER_environment_eci(atlante(finish),relative(:,end));
        append("Taxi",label,"T10",time,finish,false,path,"Atlante",0);
    end

    function arc = targetModule(time,chief,departureState)
        state = chief(time);
        period = 2*pi*sqrt(norm(state(1:3))^3/mu);
        rev = phase.outboundLambertRevolutions;
        if isempty(rev), rev = phase.phasingRevs; end
        arc = FABER_lambert_handoff(mu/1e9,Re/1000,departureState,@(dt) chief(time+dt), ...
            phase.x0_client,origin+time,period,rev,phase.outboundLambertTOF_s, ...
            phase.outboundMinimumPerigee_km);
        if ~isempty(arc)
            arc.moduleDepartureECI = state;
            arc.moduleArrivalECI = arc.referenceArrivalECI;
            arc.atlanteDepartureECI = atlante(time);
        end
    end

    function [finish,mass_kg,ok,departureState] = leaveBerth(time,mass_kg,startState)
        finish = time;
        departureState = [];
        goal = phase.taxiParkingDepartureState(:);
        chiefState = atlante(time);
        n = sqrt(mu/norm(chiefState(1:3))^3);
        dt = cfg.taxiDeparture_min*60;
        retreat = HCW_solver(startState(1:3),startState(4:6),goal(1:3),goal(4:6), ...
            dt,n,max(3,ceil(dt/min(5,cfg.sampleStep_s))+1));
        path = retreat.trajectory(1:3,:);
        range = vecnorm(path);
        inside = find(range<cfg.rpoHoldKeepOut_m);
        % Start at the serviced berth. Permit outward exit through the KOZ,
        % and reject inward motion or re-entry before the parking handoff.
        invalidExit = any(diff(inside)>1) || any(diff(range(inside))<-1e-6) || ...
            (~isempty(inside) && (inside(1)~=1 || inside(end)==numel(range)));
        label = "Taxi departure alignment";
        if invalidExit || FABER_path_clearance(path,cfg.atlanteHoldGeometry)<=0
            block("Taxi",label,time,"Berth-to-parking trajectory fails the departure clearance screen.");
            ok = false;
            return;
        end
        nextMass = burnMass(mass_kg,retreat.dvTotal,cfg.recoveryIsp_s);
        ok = massOK(nextMass,0,label,time);
        if ~ok, return; end
        if enforce
            [finish,ok] = movement("Taxi",label,"T5",time,dt,retreat.trajectory, ...
                startState,atlante,n,cfg.atlanteHoldGeometry,"Atlante",true,true,retreat.dvTotal,0);
        else
            relative = @(q) interp1(retreat.t,retreat.trajectory',min(dt,max(0,q(:)-time)),'linear')';
            finish = time+dt;
            append("Taxi",label,"T5",time,finish,true, ...
                @(q) FABER_environment_eci(atlante(q),relative(q)),"Atlante",retreat.dvTotal);
        end
        if ok
            mass_kg = nextMass;
            departureState = FABER_environment_eci(atlante(finish),retreat.finalState);
        end
    end

    function [time,endMass,berth,returnArc] = retrieve(arc,chief,time,mass_kg,retarget)
        endMass = NaN;
        berth = park;
        returnArc = [];
        outMass = burnMass(mass_kg,burnCost(arc),phase.farFieldIsp_s);
        if ~massOK(outMass,0,"Outbound Lambert",time), return; end

        outboundArrival_s = arc.arrivalEpoch_s-origin;
        retrievalSummary.Departure_s(activeTrip) = time;
        append("Taxi","Outbound Lambert","T1",time,outboundArrival_s,false,arcPath(arc),"Far field",burnCost(arc));
        time = outboundArrival_s;
        if isempty(record)
            block("Taxi","Client RPO",time,"Phase A has no complete selected RPO pair.");
            return;
        end
        client = record.Client;
        if ~matchesGate(arc,client,"Client",time), return; end
        client = setGate(client,arc.arrivalLVLH);
        geometry = obstacle([0;0;0],cfg.rpoHoldKeepOut_m,cfg.clientHoldGeometry);
        before = recoveryDV;
        [time,ok,exponent] = approach("Taxi","Client","T2",client,chief,time,geometry);
        if ~ok, return; end
        captureEntry_s = time;
        captured = rpoMass(outMass,client,record.massOutboundStart_kg,before)*exp(-exponent)+phase.payloadMass_kg;
        if ~massOK(captured,phase.payloadMass_kg,"Capture operations",time), return; end

        captureHold = @(q) fixedLVLH(chief,q,client.terminalLVLH);
        [time,ok] = operation("Taxi","Capture operations","T3",time,captureActive_s, ...
            captureHold,"Client",cfg.captureRequiresSun,false);
        if ~ok, return; end
        retrievalSummary.Capture_s(activeTrip) = time;
        retrievalSummary.CapturedMass_kg(activeTrip) = captured;

        remainder = phase.captureWait_min*60-captureActive_s;
        if remainder>1e-6
            [time,ok] = operation("Taxi","Attached capture dwell","T10",time,remainder, ...
                captureHold,"Client",false,true);
            if ~ok, return; end
        end

        epochTolerance_s = 1e-6;
        nominalReturn = budget.returnLambert;
        if enforce || retarget || (~isempty(nominalReturn) && ...
                (abs(nominalReturn.departureEpoch_s-(origin+time))>epochTolerance_s || ...
                 abs(nominalReturn.captureEpoch_s-(origin+captureEntry_s))>epochTolerance_s))
            % Anchor the captured state to the achieved approach endpoint,
            % then coast the combined stack through the scheduled service.
            client.elapsed_s = captureEntry_s-outboundArrival_s;
            returnCfg = phase;
            if isfinite(phase.captureWait_min)
                returnCfg.captureWait_min = (time-captureEntry_s)/60;
            end
            [returnArc,why] = FABER_return_lambert(mu/1e9,Re/1000,returnCfg,arc,client,captured);
        else
            returnArc = budget.returnLambert;
            why = "Phase A return transfer is open.";
        end
        if isempty(returnArc)
            block("Taxi","Return Lambert",time,why);
            return;
        end
        returnMass = burnMass(captured,burnCost(returnArc),phase.farFieldIsp_s);
        if ~massOK(returnMass,phase.payloadMass_kg,"Return Lambert",time), return; end

        start = returnArc.departureEpoch_s-origin;
        finish = returnArc.arrivalEpoch_s-origin;
        assert(abs(start-time)<=epochTolerance_s && finish>start, ...
            'FABER:TaxiReturnChronology','Taxi return arc must depart at the end of capture service and dwell.');
        append("Taxi","Return Lambert","T4",start,finish,false,arcPath(returnArc),"Far field",burnCost(returnArc));
        time = finish;
        host = record.ATLANTE;
        if ~matchesGate(returnArc,host,"Atlante",time), return; end
        host = setGate(host,returnArc.arrivalLVLH);
        geometry = obstacle([0;0;0],cfg.rpoHoldKeepOut_m,cfg.atlanteHoldGeometry);
        before = recoveryDV;
        [time,ok,exponent] = approach("Taxi","Atlante","T5",host,atlante,time,geometry);
        if ~ok, return; end
        unloaded = rpoMass(returnMass,host,record.massReturnStart_kg,before)*exp(-exponent)-phase.payloadMass_kg;
        if ~massOK(unloaded,0,"Taxi to Atlante handover",time), return; end

        berth = @(q) fixedLVLH(atlante,q,host.terminalLVLH);
        [time,ok] = operation("Taxi","Taxi to Atlante handover","T6",time, ...
            cfg.taxiHandover_min*60,berth,"Atlante",true,false);
        if ok, endMass = unloaded; end
    end

    function next = rpoMass(current,approachRecord,screenedMass,previousRecovery)
        ratio = 1-approachRecord.propellant_kg/screenedMass;
        next = burnMass(current*ratio,recoveryDV-previousRecovery,cfg.recoveryIsp_s);
    end

    function ok = massOK(current,payload,activity,time)
        ok = isfinite(current) && current>payload && ...
            (isnan(cfg.taxiDryMass_kg) || current>=cfg.taxiDryMass_kg+payload);
        if ~ok
            block("Taxi",activity,time,"Taxi mass falls below the configured usable propellant limit.");
        end
    end

    function ok = matchesGate(arc,approachRecord,leg,time)
        residual = arc.arrivalLVLH-approachRecord.transferDetails{1}.startState;
        ok = norm(residual(1:3))<=1 && norm(residual(4:6))<=0.001;
        if ~ok
            block("Taxi",leg+" RPO",time,"Retargeted gate does not match the screened RPO entry.");
        end
    end

    function r = setGate(r,state)
        r.trace{1}(:,1) = state;
        r.transferDetails{1}.startState = state;
    end

    function [finish,ok,exponent] = approach(veh,leg,mode,r,chief,time,hazards)
        finish = time; ok = true; exponent = 0;
        chiefAtStart = chief(time);
        n = sqrt(mu/norm(chiefAtStart(1:3))^3);
        for k=1:numel(r.trace)
            activity = leg+" "+string(budget.RPO_MC.phaseNames{k});
            dt = r.tofPhase(k)*60;
            if dt<=0, continue; end
            if enforce && k==1 && cfg.rpoExtraHomingHolds>0
                [stagedArrival,staged,exponent] = stagedHoming(veh,leg,mode,r,chief,finish,n,hazards,dt);
                if staged
                    finish = stagedArrival;
                    continue;
                end
            end
            trace = r.trace{k};
            if enforce && k>=7
                % Protect the uninterrupted closing chain through the HP4
                % fly-through and include the immediately following service.
                begin = r.transferDetails{4}.startState;
                bounds = rpoBounds(hazards,begin);
                [trace,dt] = terminalChain(r,cfg.sampleStep_s);
                tail = cfg.taxiHandover_min*60;
                if leg=="Client"
                    tail = captureActive_s*double(cfg.captureRequiresSun);
                end
                if ~isfinite(tail), tail=0; end
                [finish,ok] = movement(veh,leg+" closing and final approach",mode, ...
                    finish,dt,trace,begin,chief,n,bounds,leg,false,true,sum(r.dvPhase(7:9)),tail);
                return;
            end
            if mod(k,2)==0
                waitState = trace(:,1);
                bounds = rpoBounds(hazards,waitState);
                [finish,ok] = hold(veh,activity,mode,finish,dt,waitState,chief,n,bounds,leg);
            else
                begin = r.transferDetails{(k+1)/2}.startState;
                bounds = rpoBounds(hazards,begin);
                [finish,ok] = movement(veh,activity,mode,finish,dt,trace, ...
                    begin,chief,n,bounds,leg,false,true,r.dvPhase(k),0);
            end
            if ~ok, return; end
        end
    end

    function [finish,ok,exponent] = stagedHoming(veh,leg,mode,r,chief,time,n,hazards,dt)
        % Rebuild Homing 1 with stationary V-bar gates outside the AZ.
        % Preview every subleg and its waits before committing the route.
        finish = time;
        ok = false;
        exponent = 0;
        mc = budget.RPO_MC.cfg;
        p = FABER_RPO_phase_propulsion(mc,1);
        if ~isempty(p.thrusterDirections_LVLH) || ~p.enablePropulsionConstraints || ...
                isfinite(mc.maxDV_perCycle_mps) || isfinite(mc.maxPropellantCycle_kg) || ...
                isfinite(mc.maxPeakAccel_mps2)
            return;
        end
        if leg=="Client"
            geometry = mc.clientGeometry;
            waitGeometry = cfg.clientHoldGeometry;
        else
            geometry = mc.hostGeometry;
            waitGeometry = cfg.atlanteHoldGeometry;
        end
        if ~isempty(fieldnames(geometry)) && ~isequal(geometry,waitGeometry), return; end

        z = r.transferDetails{1};
        initial = z.startState;
        goal = z.targetState;
        if any([initial(2),goal(2)]>=-mc.AZ_m), return; end
        mass = phase.massTaxi_kg+phase.payloadMass_kg;
        thrust = p.thrust_N*p.nActiveThrusters*p.thrustEfficiency;
        exhaust = 9.80665*p.Isp_s;
        for extra = cfg.rpoExtraHomingHolds:-1:1
            count = extra+1;
            along = linspace(initial(2),goal(2),count+1);
            states = zeros(6,count+1);
            states(2,:) = along;
            states(:,1) = initial;
            states(:,end) = goal;
            subtime = dt/count;
            sw = cell(1,count);
            for j = 1:count
                a = states(:,j);
                b = states(:,j+1);
                step = min(5,cfg.sampleStep_s);
                sw{j} = HCW_solver(a(1:3),a(4:6),b(1:3),b(4:6), ...
                    subtime,n,max(21,ceil(subtime/step)+1));
                q = sw{j};
                % Bound both impulse durations using the fully loaded mass.
                burn = -mass*exhaust*expm1(-[q.dv1,q.dv2]/exhaust)/thrust;
                radius = vecnorm(q.trajectory(1:3,:));
                stopDistance = mc.brakingSafetyFactor*max(q.closingSpeed,0).^2/(2*thrust/mass);
                valid = q.ok && min(radius)>mc.AZ_m && ...
                    max(q.maxRelativeSpeed,norm(b(4:6)))<=mc.maxSpeed_homing1_mps && ...
                    FABER_path_clearance(q.trajectory(1:3,:),hazards)>0 && ...
                    all(burn<=mc.maxBurnDuration_s) && ...
                    sum(burn)<=subtime*mc.maxBurnFraction && ...
                    (~mc.checkBrakingDistance || all(stopDistance+mc.brakingMargin_m<radius-mc.AZ_m));
                if ~valid, sw{j} = []; break; end
            end
            if any(cellfun(@isempty,sw)), continue; end
            counts = [height(events),numel(paths),height(holds),height(issues)];
            beforeDV = recoveryDV;
            t = time;
            cost = 0;
            for j = 1:count
                a = states(:,j);
                q = sw{j};
                label = leg+" Homing 1 stage "+j+" of "+count;
                [t,safe] = movement(veh,label,mode,t,subtime,q.trajectory,a,chief,n, ...
                    rpoBounds(hazards,a),leg,false,true,q.dvTotal,0);
                if ~safe, break; end
                cost = cost+q.dvTotal;
            end
            if safe
                finish = t;
                exponent = (cost-r.dvPhase(1))/exhaust;
                ok = true;
                return;
            end
            events = events(1:counts(1),:);
            paths = paths(1:counts(2),1);
            holds = holds(1:counts(3),:);
            issues = issues(1:counts(4),:);
            recoveryDV = beforeDV;
        end
    end

    function [finish,ok,departure] = reservedRelocation(veh,tag,mode,r,time,hostReady)
        % Reserve all three legs and any intermediate holds before leaving
        % the attached location. Discard the ledger of a failed preview.
        counts = [height(events),numel(paths),height(holds),height(issues),height(assemblyHoldPoints)];
        beforeDV = recoveryDV;
        departure = time;
        if nargin<6, hostReady = 0; end
        offsets = 0;
        if enforce && cfg.allowKikiAttachedWaits
            offsets = 0:cfg.assemblyDepartureSearchStep_s:cfg.maxWait_s;
        elseif ~enforce && hostReady>time
            offsets = [0 hostReady-time];
        end
        n = sqrt(mu/(Re+1000*phase.h_target_km)^3);
        % Protect the Atlante center and both modeled attachment interfaces.
        % Attached waits bypass this free-flight screen in movement().
        hazards = obstacle([zeros(3,1),r.source_m(:),r.target_m(:)], ...
            0,cfg.assemblyHoldGeometry);
        existingMargin = 0;
        if isfield(hazards,'extraRadius_m'), existingMargin = hazards.extraRadius_m; end
        % Apply the KOZ buffer from the surface of configured geometry.
        hazards.extraRadius_m = existingMargin+assemblyHoldKOZ;
        routes = {[]};
        failure = "";
        best = [];
        bestScore = [Inf Inf Inf];
        route = 1;
        while route<=numel(routes)
            stages = routes{route};
            transit = r.transferTOF_min*60;
            if ~isempty(stages), transit = sum([stages.duration]); end
            for delay = offsets
                feasible = false;
                earliestFinish = time+delay+transit+(r.exitTOF_min+r.finalTOF_min)*60;
                if earliestFinish>min(cfg.maxDays*86400,bestScore(1)+1e-6)
                    break;
                end
                if delay>0
                    x0 = [r.source_m(:);zeros(3,1)];
                    append(veh,"Attached wait before "+tag,"K11",time,time+delay,false, ...
                        @(q) fixedLVLH(atlante,q,x0),tag,0);
                end
                [finish,ok] = relocation(veh,tag,mode,r,time+delay,n,hazards,stages);
                if ok
                    first = find(events.Activity==tag+" departure" & events.Vehicle==veh,1,'last');
                    departure = events.Start_s(first);
                    terminalStart = finish-r.finalTOF_min*60;
                    if terminalStart<hostReady-1e-6
                        failure = "Host approach would start before Rango finishes assembly.";
                    elseif ~enforce || departure-time<=cfg.maxWait_s
                        if ~enforce, return; end
                        feasible = true;
                        score = [finish, sunlightWait(counts(2)+1), ...
                            sum(events.DeltaV_mps(counts(1)+1:end))];
                        if isequal(sortrows([score;bestScore],[1 2 3]),[score;bestScore])
                            bestScore = score;
                            best = struct('events',events(counts(1)+1:end,:), ...
                                'paths',{paths(counts(2)+1:end)},'holds',holds(counts(3)+1:end,:), ...
                                'points',assemblyHoldPoints(counts(5)+1:end,:), ...
                                'recoveryDV',recoveryDV,'departure',departure);
                        end
                        % A continuous transfer starting immediately needs no hold.
                        if route==1 && departure==time && finish<=earliestFinish+1e-6
                            return;
                        end
                    else
                        failure = "The departure lies beyond the configured wait limit.";
                    end
                end
                if failure=="" && height(issues)>counts(4)
                    failure = issues.Activity(end)+" - "+issues.Reason(end);
                end
                events = events(1:counts(1),:);
                paths = paths(1:counts(2),1);
                holds = holds(1:counts(3),:);
                issues = issues(1:counts(4),:);
                assemblyHoldPoints = assemblyHoldPoints(1:counts(5),:);
                recoveryDV = beforeDV;
                if feasible, break; end
            end
            if route==1 && enforce && cfg.assemblyExtraHolds>0
                routes = [routes assemblyHoldingRoutes(r,n,hazards)];
            end
            route = route+1;
        end
        if ~isempty(best)
            events = [events;best.events];
            paths = [paths;best.paths];
            holds = [holds;best.holds];
            assemblyHoldPoints = [assemblyHoldPoints;best.points];
            recoveryDV = best.recoveryDV;
            departure = best.departure;
            finish = bestScore(1);
            ok = true;
            return;
        end
        finish = time;
        ok = false;
        block(veh,tag,time,"Stayed attached. No safe relocation schedule within the search horizon. "+failure);
    end

    function secondsSunlit = sunlightWait(first)
        secondsSunlit = 0;
        for index = first:numel(paths)
            path = paths{index};
            if path.stop<=path.start || ~contains(path.label,"wait before"), continue; end
            edges = linspace(path.start,path.stop,ceil((path.stop-path.start)/cfg.sampleStep_s)+1);
            mid = (edges(1:end-1)+edges(2:end))/2;
            fraction = FABER_environment_light(solar,mid,path.state(mid),cfg.aspectAxisLVLH,Re);
            durations = diff(edges);
            secondsSunlit = secondsSunlit+sum(durations(fraction>=cfg.sunRequiredFraction));
        end
    end

    function [finish,ok] = relocation(veh,tag,mode,r,time,n,hazards,stages)
        if isempty(stages)
            transit = struct('trace',r.transferPath,'duration',r.transferTOF_min*60, ...
                'dv',r.transferDV_mps);
        else
            transit = stages;
        end
        start = [r.exitPath(1:3,1);zeros(3,1)];
        tail = 0;
        if ~isempty(stages), tail=transit(1).duration; end
        [finish,ok] = movement(veh,tag+" departure",mode,time,r.exitTOF_min*60, ...
            r.exitPath,start,atlante,n,hazards,tag,true,true,r.exitDV_mps,tail);
        if ~ok, return; end

        for stageIndex = 1:numel(transit)
            part = transit(stageIndex);
            start = [part.trace(1:3,1);zeros(3,1)];
            label = tag+" gate transfer";
            tail = 0;
            if ~isempty(stages)
                label = label+" stage "+stageIndex+" of "+numel(transit);
                if stageIndex==numel(transit), tail=r.finalTOF_min*60; end
            end
            [finish,ok] = movement(veh,label,mode,finish,part.duration,part.trace, ...
                start,atlante,n,hazards,tag,false,isempty(stages) || stageIndex>1,part.dv,tail);
            if ~ok, return; end
            if stageIndex<numel(transit)
                gate = part.trace(1:3,end);
                assemblyHoldPoints(end+1,:) = {veh,tag,stageIndex,gate(1),gate(2),gate(3),finish};
            end
        end
        start = [r.finalPath(1:3,1);zeros(3,1)];
        [finish,ok] = movement(veh,tag+" terminal arrival",mode,finish,r.finalTOF_min*60, ...
            r.finalPath,start,atlante,n,hazards,tag,false,isempty(stages),r.finalDV_mps,0);
    end

    function routes = assemblyHoldingRoutes(r,n,hazards)
        % Only add stationary V-bar states. Retain the two original
        % endpoint RPO segments and the Phase A gate/speed constraints.
        routes = {};
        if ~isfield(budget.assemblyRelocations,'options'), return; end
        limits = budget.assemblyRelocations.options;
        if ~isempty(fieldnames(limits.pathGeometry)) && ...
                ~isequal(limits.pathGeometry,cfg.assemblyHoldGeometry)
            return;
        end
        if ~isfield(phase,'kikiTransferPropulsion'), return; end
        propulsion = phase.kikiTransferPropulsion;
        if isempty(fieldnames(propulsion)), return; end
        mass = phase.massKiki_kg+phase.massRango_kg+phase.payloadMass_kg;
        force = propulsion.nActiveThrusters*propulsion.thrust_N*propulsion.thrustEfficiency;
        exhaust = 9.80665*propulsion.Isp_s;
        a = r.transferPath(1:3,1);
        b = r.transferPath(1:3,end);
        center = (a(2)+b(2))/2;
        directions = 1;
        if b(2)<a(2), directions = -1; end
        scores = zeros(0,2);
        for count = 1:cfg.assemblyExtraHolds
            stationSets = center+[0;-40;40;-80;80;-120;120;-180;180];
            if count==2, stationSets = stationSets+directions*[-30 30]; end
            % Add asymmetric splits so the first subleg can use a short sun window.
            fractions = [0.2;0.35;0.5;0.65;0.8];
            if count==2, fractions = [0.2 0.5;0.2 0.8;0.35 0.65;0.5 0.8]; end
            stationSets = unique([stationSets;a(2)+fractions*(b(2)-a(2))],'rows','stable');
            for stations = stationSets'
                gates = [zeros(1,count);stations';zeros(1,count)];
                if FABER_path_clearance(gates,hazards)<=0, continue; end
                points = [a,gates,b];
                stages = struct('trace',{},'duration',{},'dv',{});
                for sublegIndex = 1:count+1
                    [stages(sublegIndex),ok] = checkedSubleg(points(:,sublegIndex),points(:,sublegIndex+1)); %#ok<AGROW>
                    if ~ok, break; end
                end
                if ~ok || sum([stages.dv])>limits.maxTransferDV_mps, continue; end
                routes{end+1} = stages; %#ok<AGROW>
                scores(end+1,:) = [sum([stages.duration]),sum([stages.dv])]; %#ok<AGROW>
            end
        end
        [~,order] = sortrows(scores,[1 2]);
        routes = routes(order);

        function [stage,ok] = checkedSubleg(from,to)
            stage = struct('trace',[],'duration',NaN,'dv',NaN);
            ok = false;
            if norm(to-from)<1, return; end
            for minutes = 5:5:cfg.assemblyHoldSublegMax_min
                duration = minutes*60;
                sol = HCW_solver(from,zeros(3,1),to,zeros(3,1),duration,n, ...
                    max(21,ceil(duration/5)+1));
                x = sol.trajectory(1:3,:);
                burn = -mass*exhaust*expm1(-sol.dvTotal/exhaust)/force;
                ok = sol.ok && sol.positionError<=1e-3 && sol.velocityError<=1e-6 && ...
                    sol.maxRelativeSpeed<=limits.maxTransferSpeed_mps && ...
                    min(vecnorm(x-r.source_m(:)))>=limits.gateDistance_m-1e-5 && ...
                    min(vecnorm(x-r.target_m(:)))>=max(limits.gateDistance_m-1e-5,limits.minTargetRange_m) && ...
                    FABER_path_clearance(x,cfg.assemblyHoldGeometry)>0 && burn<=0.10*duration;
                if ok
                    stage = struct('trace',sol.trajectory,'duration',duration,'dv',sol.dvTotal);
                    return;
                end
            end
        end
    end

    function [finish,ok] = movement(veh,label,mode,time,dt,trace,x0,chief,n,hazards,leg,attached,canWait,dv,tail)
        if size(trace,1)==3, trace=[trace;zeros(size(trace))]; end
        step = linspace(0,dt,max(2,ceil(dt/cfg.sampleStep_s)+1));
        relative = interp1(linspace(0,dt,size(trace,2)),trace',step,'linear')';
        pathAt = @(a,t) FABER_environment_eci(chief(t), ...
            interp1(step,relative',min(dt,max(0,t(:)-a)),'linear')');
        coverage = step;
        if tail>0
            coverage = unique([step,dt+linspace(0,tail,max(2,ceil(tail/cfg.sampleStep_s)+1))]);
        end
        start = daylight(time,dt+tail,pathAt,coverage,chief);
        finish = time; ok = isfinite(start);
        if ~ok
            required_min = (dt+tail+2*cfg.sunGuard_s)/60;
            reason = string(sprintf("Needs %.1f min of continuous sunlight, including %.1f min for " + ...
                "the following operation and %.1f min of guard time. No window fits within %.1f h.", ...
                required_min,tail/60,2*cfg.sunGuard_s/60,cfg.maxWait_s/3600));
            block(veh,label,time,reason);
            return;
        end
        if start>time
            if attached && startsWith(veh,"Kiki ") && ~cfg.allowKikiAttachedWaits
                block(veh,label,time,"Departure requires an attached wait for sunlight.");
                ok = false; return;
            end
            if ~canWait
                block(veh,label,time,"Sunlight unavailable at a fly-through gate. No hold is authorized.");
                ok = false; return;
            end
            if attached
                waitMode = holdMode(veh);
                append(veh,"Attached wait before "+label,waitMode,time,start,false, ...
                    @(q) fixedLVLH(chief,q,x0),leg,0);
            else
                [start,ok] = waitAndRecover(veh,label,mode,time,start,dt,relative,step,coverage, ...
                    x0,chief,n,hazards,leg);
                if ~ok, return; end
            end
        end
        finish = start+dt;
        x = @(t) FABER_environment_eci(chief(t), ...
            interp1(step,relative',min(dt,max(0,t(:)-start)),'linear')');
        append(veh,label,mode,start,finish,true,x,leg,dv);
    end

    function [start,ok] = waitAndRecover(veh,label,mode,time,start,dt,relative,step,coverage,x0,chief,n,hazards,leg)
        [drift,rel] = holdScreen(x0,start-time,n,hazards);
        holds(end+1,:) = {veh,label,time,start,drift.maxDrift,drift.clearance,drift.ok};
        ok = drift.ok;
        if ~ok
            block(veh,label,time,"Eclipse wait fails the passive drift or clearance screen.");
            return;
        end
        endState = rel(:,end);
        append(veh,"Eclipse wait before "+label,holdMode(veh),time,start,false, ...
            @(t) FABER_environment_eci(chief(t),hcwStates(x0,t-time,n)),leg,0);
        if norm(endState-x0)<1e-5
            return;
        end
        trim_s = cfg.recoveryTime_s;
        trim = HCW_solver(endState(1:3),endState(4:6),x0(1:3),x0(4:6),trim_s,n, ...
            max(3,ceil(trim_s/cfg.sampleStep_s)+1));
        check = FABER_path_clearance(trim.trajectory(1:3,:),hazards)>0;
        if isfield(hazards,'maxRange_m')
            check = check && max(vecnorm(trim.trajectory(1:3,:)))<hazards.maxRange_m;
        end
        trimTimes = start+trim.t;
        trimChief = chief(trimTimes);
        trimLit = lit(FABER_environment_eci(trimChief,trim.trajectory),trimTimes) && ...
            lit(trimChief,trimTimes);
        guard = coverage(end)+linspace(0,cfg.sunGuard_s, ...
            max(2,ceil(cfg.sunGuard_s/cfg.sampleStep_s)+1));
        moveOffsets = unique([coverage,guard]);
        moveTimes = start+trim_s+moveOffsets;
        moveRelative = interp1(step,relative',min(dt,moveOffsets),'linear')';
        moveChief = chief(moveTimes);
        moveLit = lit(FABER_environment_eci(moveChief,moveRelative),moveTimes) && ...
            lit(moveChief,moveTimes);
        if moveTimes(end)>cfg.maxDays*86400 || ~check || ~trimLit || ~moveLit || ...
                trim.dvTotal>cfg.maxRecoveryDV_mps || ...
                max(trim.relativeSpeed)>cfg.maxRecoverySpeed_mps
            block(veh,label,start,"Safe drift, but sunlit reacquisition and its next transfer did not pass.");
            ok = false; return;
        end
        trimStart = start;
        append(veh,"Reacquire hold before "+label,mode,start,start+trim_s,true, ...
            @(q) FABER_environment_eci(chief(q),interp1(trim.t,trim.trajectory', ...
            min(trim_s,max(0,q(:)-trimStart)),'linear')'),leg,trim.dvTotal);
        recoveryDV = recoveryDV+trim.dvTotal;
        start = start+trim_s;
    end

    function [finish,ok] = hold(veh,label,mode,time,dt,x0,chief,n,hazards,leg)
        finish = time+dt;
        q = linspace(time,finish,max(2,ceil(dt/cfg.sampleStep_s)+1));
        shadow = ~lit(fixedLVLH(chief,q,x0),q);
        ok = true;
        if enforce && shadow
            [drift,rel] = holdScreen(x0,dt,n,hazards);
            restore = norm(rel(1:3,end)-x0(1:3))<=cfg.holdContinuationPosition_m && ...
                norm(rel(4:6,end)-x0(4:6))<=cfg.holdContinuationVelocity_mps;
            holds(end+1,:) = {veh,label,time,finish,drift.maxDrift,drift.clearance,drift.ok && restore};
            if ~(drift.ok && restore)
                block(veh,label,time,"Phase A hold cannot drift through eclipse and resume within tolerances.");
                finish = time; ok = false; return;
            end
            path = @(q) FABER_environment_eci(chief(q),hcwStates(x0,q-time,n));
        else
            path = @(q) fixedLVLH(chief,q,x0);
        end
        append(veh,label,holdMode(veh),time,finish,false,path,leg,0);
    end

    function [result,relative] = holdScreen(x0,dt,n,hazards)
        q = linspace(0,dt,max(2,ceil(dt/cfg.sampleStep_s)+1));
        [relative,phi] = hcwStates(x0,q,n);
        maxDrift = 0; clearance = Inf;
        for k=1:numel(q)
            % Circumscribed error radius of the propagated initial-state box.
            radius = norm(abs(phi(1:3,:,k))*cfg.holdErrorLVLH(:));
            if isfield(hazards,'extraRadius_m')
                radius = radius+hazards.extraRadius_m;
            end
            maxDrift = max(maxDrift,norm(relative(1:3,k)-x0(1:3))+radius);
            clearance = min(clearance,FABER_clearance_m(relative(1:3,k),hazards,radius));
            if isfield(hazards,'maxRange_m')
                clearance = min(clearance,hazards.maxRange_m-norm(relative(1:3,k))-radius);
            end
        end
        result = struct('maxDrift',maxDrift,'clearance',clearance, ...
            'ok',clearance>0 && maxDrift<=cfg.maxHoldDrift_m);
    end

    function bounds = rpoBounds(bounds,x0)
        az = budget.RPO_MC.cfg.AZ_m;
        if norm(x0(1:3))>=az
            bounds.radii_m(1) = max(bounds.radii_m(1),az);
        else
            bounds.maxRange_m = az;
        end
    end

    function [finish,ok] = operation(veh,label,mode,time,dt,x,leg,sunRequired,attached)
        finish = time;
        ok = isfinite(dt) && dt>=0;
        if ~ok
            append(veh,label+" (duration open)",mode,time,time,sunRequired,x,leg,NaN);
            block(veh,label,time,"Duration is open. Set the handover or service duration explicitly.");
            return;
        end
        if dt==0
            append(veh,label,mode,time,time,sunRequired,x,leg,0);
            return;
        end
        start = time;
        if sunRequired
            offset = linspace(0,dt,max(2,ceil(dt/cfg.sampleStep_s)+1));
            chief = atlante;
            if leg=="Client", chief=clientChief; end
            start = daylight(time,dt,@(~,q) x(q),offset,chief);
        end
        if ~isfinite(start) || (start>time && ~attached)
            block(veh,label,time,"No sunlight window with a confirmed attached hold.");
            ok = false; return;
        end
        if start>time
            if startsWith(veh,"Kiki ") && ~cfg.allowKikiAttachedWaits
                block(veh,label,time,"Operation requires an attached wait for sunlight.");
                ok = false; return;
            end
            append(veh,"Attached wait before "+label,holdMode(veh),time,start,false,x,leg,0);
        end
        finish = start+dt;
        append(veh,label,mode,start,finish,sunRequired,x,leg,0);
    end

    function start = daylight(time,dt,x,offset,target)
        start = time;
        if ~enforce, return; end
        candidates = time+(0:cfg.searchStep_s:cfg.maxWait_s);
        candidates = candidates(candidates+dt+cfg.sunGuard_s<=cfg.maxDays*86400);
        if ~isempty(candidates)
            % Endpoints are included in the full check. Drop eclipsed chief
            % endpoints in one pass before sampling each candidate path.
            ends = candidates+offset(end);
            startLight = FABER_environment_light(solar,candidates,target(candidates),cfg.aspectAxisLVLH,Re);
            endLight = FABER_environment_light(solar,ends,target(ends),cfg.aspectAxisLVLH,Re);
            candidates = candidates(startLight>=cfg.sunRequiredFraction & endLight>=cfg.sunRequiredFraction);
        end
        for t0 = candidates
            q = t0+offset;
            % Hold each LVLH endpoint fixed during the adjacent lighting guard.
            guardSamples = max(2,ceil(cfg.sunGuard_s/cfg.sampleStep_s)+1);
            guardedTime = unique([linspace(max(0,t0-cfg.sunGuard_s),t0,guardSamples), ...
                q,linspace(q(end),q(end)+cfg.sunGuard_s,guardSamples)]);
            states = x(t0,guardedTime);
            if lit(states,guardedTime) && lit(target(guardedTime),guardedTime)
                start = t0; return;
            end
        end
        start = NaN;
    end

    function ok = lit(states,t)
        light = FABER_environment_light(solar,t,states,cfg.aspectAxisLVLH,Re);
        ok = all(light>=cfg.sunRequiredFraction);
    end

    function fn = arcPath(arc)
        a = arc.departureEpoch_s-origin;
        dt = arc.transferTime_s;
        opts = odeset('RelTol',1e-11,'AbsTol',1e-8);
        sol = ode113(@(~,x) [x(4:6);-mu*x(1:3)/norm(x(1:3))^3], ...
            [0 dt],arc.departurePostBurnECI,opts);
        fn = @(t) deval(sol,min(dt,max(0,t(:)'-a)));
    end

    function append(veh,label,mode,a,b,sunRequired,x,leg,dv)
        assert(b>=a && b<=cfg.maxDays*86400,'Activity outside the study horizon.');
        events(end+1,:) = {veh,label,mode,a,b,sunRequired,dv,activeTrip};
        paths{end+1,1} = struct('vehicle',veh,'label',label,'leg',leg,'start',a,'stop',b, ...
            'state',x,'sunRequired',sunRequired,'clientChief',clientChief,'retrieval',activeTrip);
    end

    function block(veh,label,t,why)
        issues(end+1,:) = {veh,label,t,string(why)};
    end

    function addLink(source,destination,a,b,power,kind)
        if nargin<6, kind="Charge"; end
        if b>a && power>0
            links(end+1,:) = {source,destination,a,b,power,kind};
        end
    end

    function carryRango(first,rango,label)
        last = numel(paths);
        for i=first:last
            p = paths{i};
            activity = label;
            if startsWith(p.label,"Eclipse wait") || startsWith(p.label,"Attached wait")
                activity = p.label+" (Rango retained)";
            end
            append(rango,activity,"R8",p.start,p.stop,p.sunRequired,p.state,p.leg,0);
        end
    end

    function finish = hostRecharge(kiki,rango,time,site,tag,duration)
        finish = time;
        if nargin<6, duration = cfg.rangoHostCharge_min; end
        if duration<=0, return; end
        start = time+cfg.rangoChargeConnect_min*60;
        finish = start+duration*60;
        append(kiki,"Kiki connecting to Rango at host","K6c",time,start,false,site,tag,0);
        append(kiki,"Kiki attached at host charging Rango","K6",start,finish,false,site,tag,0);
        append(rango,"Rango charge connection at host","R5",time,start,false,site,tag,0);
        append(rango,"Rango charging from Kiki at host","R5c",start,finish,false,site,tag,0);
        addLink(kiki,rango,start,finish,cfg.rangoPort_kW);
    end

    function [finish,ok] = prepareCharge(kiki,rango,tag,time,home,minutes)
        finish = time;
        ok = true;
        if any(minutes>0) && ~cfg.independentKikiPorts
            duration = 60*sum(minutes)+60*cfg.rangoChargeConnect_min*(minutes(2)>0);
            available = chargerWindow(finish,duration);
            if available>finish
                append(kiki,tag+" wait for Atlante charger","KB",finish,available,false,home,tag,0);
                finish = available;
            end
        end
        if minutes(2)>0
            [finish,ok] = operation(kiki,tag+" connect Rango charge link","K6c",finish, ...
                cfg.rangoChargeConnect_min*60,home,tag,false,true);
            if ~ok, return; end
            a = finish;
            [finish,ok] = operation(kiki,tag+" charge Rango at Atlante","K7",a, ...
                minutes(2)*60,home,tag,false,true);
            if ~ok, return; end
            append(rango,tag+" receive charge","R5",a,finish,false,home,tag,0);
            addLink(kiki,rango,a,finish,cfg.rangoPort_kW);
            addLink("Atlante",kiki,a,finish,cfg.kikiPort_kW);
            atlanteChargeReservations(end+1,:) = [a finish];
        end
        if minutes(1)>0
            a = finish;
            [finish,ok] = operation(kiki,tag+" recharge at Atlante","K7",a, ...
                minutes(1)*60,home,tag,false,true);
            if ~ok, return; end
            addLink("Atlante",kiki,a,finish,cfg.kikiPort_kW);
            atlanteChargeReservations(end+1,:) = [a finish];
        end
    end

    function start = chargerWindow(start,duration)
        % A pair may fit into a gap before another pair's later charge.
        for interval = sortrows(atlanteChargeReservations,1)'
            if start+duration<=interval(1), break; end
            start = max(start,interval(2));
        end
    end

    function rememberAttachedStop(kiki,rango,time,state,tag,location,rangoMode)
        safeStops{end+1,1} = struct('kiki',kiki,'rango',rango,'t',time,'state',state, ...
            'tag',tag,'location',location,'rangoMode',rangoMode);
    end

    function [finish,ok] = rangoTransfer(kiki,rango,label,start,site,tag,standby)
        [finish,ok] = operation(kiki,label,"K5",start,cfg.rangoTransfer_min*60,site,tag,true,true);
        if ok && cfg.rangoTransfer_min>0
            begin = finish-cfg.rangoTransfer_min*60;
            if begin>start+1e-6
                append(rango,"Attached wait at assembly site before "+label, ...
                    standby,start,begin,false,site,tag,0);
            end
            append(rango,label,"R1",begin,finish,true,site,tag,0);
        end
    end

    function finish = postFluidTopup(start,dock)
        finish = start;
        if cfg.postFluidTopup_min==0, return; end
        if ~cfg.independentKikiPorts
            start = chargerWindow(start,2*cfg.postFluidTopup_min*60);
        end
        for pair=1:2
            kiki = "Kiki "+pair; rango = "Rango "+pair;
            finish = start+cfg.postFluidTopup_min*60;
            append(kiki,"Post-refuel top-up","K7",start,finish,false,dock,"Service",0);
            addLink("Atlante",kiki,start,finish,cfg.kikiPort_kW);
            atlanteChargeReservations(end+1,:) = [start finish];
            if cfg.retainRangoForRelocations
                append(rango,"Retained top-up","R5",start,finish,false,dock,"Service",0);
                addLink(kiki,rango,start,finish,cfg.rangoPort_kW);
            end
            if ~cfg.independentKikiPorts, start = finish; end
        end
    end

    function dockedPower(stop)
        % Cover standby loads through the PM4 retained electrical topology.
        % Hold the shared fluid interface clear during Atlante A4 operations.
        input = fullfile(fileparts(mfilename('fullpath')),'input', ...
            "power_modes_"+cfg.cluster+".csv");
        power = readtable(input,'TextType','string');
        e = events;
        scheduledLinks = links;
        edges = unique([0;stop;e.Start_s;e.End_s;scheduledLinks.Start_s;scheduledLinks.End_s]);
        for j=1:numel(edges)-1
            a = edges(j); b = edges(j+1); m = (a+b)/2;
            active = e.Start_s<=m & e.End_s>m;
            if any(active & e.Vehicle=="Atlante" & e.Mode=="A4")
                continue;
            end
            for pair=1:2
                offDock = away{pair};
                if any(offDock(:,1)<=m & offDock(:,2)>m)
                    continue;
                end
                kiki = "Kiki "+pair; rango = "Rango "+pair;
                if any(active & (e.Vehicle==kiki | e.Vehicle==rango) & e.Activity=="Post-stop state open")
                    continue;
                end
                receiving = scheduledLinks.Start_s<=m & scheduledLinks.End_s>m;
                rangoPower = 0;
                if (cfg.retainRangoForRelocations || cfg.rangoStaysOnHost) && m<deploymentAt(pair) && ...
                        ~any(receiving & scheduledLinks.Receiver==rango)
                    q = e.Mode(active & e.Vehicle==rango);
                    if isempty(q), q="R8"; end
                    rangoPower = power.Mean_W(power.Mode==q(1) & power.Vehicle=="Rango")/1000;
                    addLink(kiki,rango,a,b,rangoPower,"Docked support");
                end
                if ~any(receiving & scheduledLinks.Receiver==kiki)
                    q = e.Mode(active & e.Vehicle==kiki);
                    if isempty(q), q="KB"; end
                    own = power.Mean_W(power.Mode==q(1) & power.Vehicle=="Kiki")/1000;
                    addLink("Atlante",kiki,a,b,own+rangoPower/0.90,"Docked support");
                end
            end
        end
    end
end

function [path,duration] = terminalChain(r,sampleStep)
times = [];
states = [];
duration = 0;
for k=7:9
    dt = 60*r.tofPhase(k);
    if dt<=0, continue; end
    q = duration+linspace(0,dt,size(r.trace{k},2));
    use = true(size(q));
    if ~isempty(times), use(1)=false; end
    times = [times,q(use)]; %#ok<AGROW>
    states = [states,r.trace{k}(:,use)]; %#ok<AGROW>
    duration = duration+dt;
end
q = linspace(0,duration,max(2,ceil(duration/sampleStep)+1));
path = interp1(times,states',q,'linear')';
end

function x = fixedLVLH(chief,t,state)
x = FABER_environment_eci(chief(t),repmat(state(:),1,numel(t)));
end

function geometry = obstacle(points,radius,geometry)
centers = points';
radii = repmat(radius,size(points,2),1);
if isfield(geometry,'centers_m')
    centers = [centers;geometry.centers_m];
    if isfield(geometry,'radii_m')
        radii = [radii;geometry.radii_m(:)];
    else
        radii = [radii;zeros(size(geometry.centers_m,1),1)];
    end
end
geometry.centers_m = centers;
geometry.radii_m = radii;
end

function mode = holdMode(veh)
mode = "K11";
if veh=="Taxi", mode = "T10"; end
if startsWith(veh,"Rango"), mode = "R7"; end
end

function [x,phi] = hcwStates(x0,t,n)
A = [zeros(3) eye(3); 3*n^2 0 0 0 2*n 0;0 0 0 -2*n 0 0;0 0 -n^2 0 0 0];
x = zeros(6,numel(t)); phi = zeros(6,6,numel(t));
for i=1:numel(t)
    phi(:,:,i) = expm(A*t(i));
    x(:,i) = phi(:,:,i)*x0;
end
end

function v = burnCost(arc)
v = norm(arc.departureBurn_mps)+norm(arc.arrivalBurn_mps);
end

function mass = burnMass(initial,dv,isp)
mass = initial*exp(-dv/(9.80665*isp));
end
