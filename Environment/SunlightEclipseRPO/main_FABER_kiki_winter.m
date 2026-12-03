function [study,budget] = main_FABER_kiki_winter(outputFolder,kozFactor,budget,cadenceFolder,tripsPerModule,options)
% Run two winter deliveries and plot the Taxi and assembly duty cycles.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root,fullfile(root,'Environment'));

if nargin<2 || isempty(kozFactor), kozFactor = 1; end

validateattributes(kozFactor,{'numeric'},{'scalar','real','finite','>=',1});

if nargin<1 || isempty(outputFolder)
    outputFolder = fullfile(pwd,sprintf('Kiki_Winter_KOZx%g',kozFactor));
end

if nargin>=4 && ~isempty(cadenceFolder)
    if nargin<5 || isempty(tripsPerModule), tripsPerModule = 4; end
    if nargin<6, options = struct(); end
    validateattributes(tripsPerModule,{'numeric'},{'scalar','integer','positive','finite'});
    [study.roundTrips,study.charging,study.comparison,study.events, ...
        study.options,study.deliveryCapacity,plotData] = ...
        assemblyCadence(cadenceFolder,tripsPerModule,options);
    study.openItems = plotData.openItems;
    if ~isfolder(outputFolder), mkdir(outputFolder); end
    writetable(study.roundTrips,fullfile(outputFolder,'Assembly_Round_Trips.csv'));
    writetable(study.charging,fullfile(outputFolder,'Assembly_Charging.csv'));
    writetable(study.events,fullfile(outputFolder,'Assembly_Timeline.csv'));
    writetable(study.deliveryCapacity,fullfile(outputFolder,'Assembly_Delivery_Capacity.csv'));
    writetable(study.openItems,fullfile(outputFolder,'Assembly_Open_Items.csv'));
    fprintf('%s replay complete. Tables saved in %s.\n',study.options.season,outputFolder);
    study.figure = gobjects(0);
    study.figureTabs = gobjects(0);
    if study.options.makePlots
        fprintf('Building %s duty-cycle tabs...\n',study.options.season);
        [study.figure,study.figureTabs] = FABER_environment_plots(plotData);
        if study.options.exportPNG
            fprintf('Exporting %s duty-cycle PNG...\n',study.options.season);
            ax = findobj(study.figureTabs(1),'Type','axes');
            exportgraphics(ax,fullfile(outputFolder,'Environment_EPS_Duty_Cycle.png'),'Resolution',160);
            for tag = ["Environment_Module_1_Taxi_RPO_Assembly", ...
                    "Environment_Rango_First_Batch_Charge","Environment_Rango_First_Batch_Charge_2"]
                focused = findobj(study.figureTabs,'Tag',tag);
                if isscalar(focused)
                    ax = findobj(focused,'Type','axes');
                    exportgraphics(ax,fullfile(outputFolder,tag+".png"),'Resolution',160);
                end
            end
        end
    end
    return;
end

if nargin<3 || isempty(budget)
    budget = MA_vehicle_budget_phaseA(struct('N_RPO_MC',30, ...
        'captureWait_min',45,'handoverWait_min',10,'veicLoading_min',5, ...
        'outboundAtlanteRAAN_deg',180,'runAnnualSK',false, ...
        'includeMomentumUnloading',false));
elseif ~isfield(budget.cfg,'kikiTransferPropulsion')
    defaults = FABER_phaseA_defaults();
    budget.cfg.kikiTransferPropulsion = defaults.kikiTransferPropulsion;
end


cfg = struct('epochUTC',datetime(2038,2,1,'TimeZone','UTC'), ...
    'useToolbox',false,'captureActive_min',5,'assemblyModuleIndices',[1 2], ...
    'assemblyExtraHolds',2,'assemblyHoldKOZFactor',kozFactor, ...
    'assemblyTimelineDetails',true,'makePlots',true,'standbyAfter_min',120, ...
    'outputFolder',outputFolder);

cfg.retrievals = struct('moduleId',{'A','B'},'phaseAngle_deg',{20,10},'cargoCount',1);

study = run_faber_environment(budget,cfg);

mission = findobj(study.figureTabs,'Tag','Environment_EPS_Duty_Cycle');

if isscalar(mission), mission.Parent.SelectedTab = mission; end

end

function [roundTrips,charging,comparison,timeline,options,deliveryCapacity,out] = assemblyCadence(cadenceFolder,tripsPerModule,options)
% Screen repeated assembly work using the winter schedule and EPS exports.
% This replays durations and battery withdrawals, without propagating new RPO epochs.
readExport = @(folder,name) readtable(fullfile(folder,"Environment_"+name+".csv"), ...
    'TextType','string');
defaults = struct('respectSunlight',true,'leaveRangoOnHost',true, ...
    'rangoAssembly_min',30,'rangoInstallationsPerVisit',3, ...
    'rangoWelding_min',9,'rangoCooldown_min',2,'useBatteryN1',true, ...
    'rangoChargeConnect_min',5,'rangoWorkBetweenCharges_min',[], ...
    'makePlots',true,'exportPNG',true,'independentKikiPorts',true,'season',"Winter", ...
    'chargeRangoAfterBatch',false,'assumeCargoAvailable',false,'kikiChargeEveryRoundTrips',0, ...
    'allowEarlyKikiTopup',true,'taxiDeliveriesToPlot',0);
for field = string(fieldnames(options))'
    assert(isfield(defaults,field),'Unknown assembly option %s.',field);
    defaults.(field) = options.(field);
end
options = defaults;
assert(options.leaveRangoOnHost,'Assembly duty-cycle cases require Rango to stay at the host.');
options.season = string(validatestring(options.season,{'Winter','Summer'}));
fprintf('Replaying %d assembly round trips per module for %s...\n',tripsPerModule,options.season);
if options.season=="Summer"
    fiveModuleFolder = fullfile(cadenceFolder,'Seasonal_Five','Summer');
    calibrationFolder = fiveModuleFolder;
else
    fiveModuleFolder = fullfile(cadenceFolder,'Winter_On_Demand_Five');
    calibrationFolder = fullfile(cadenceFolder,'Kiki_Winter_Duty_Cycles');
end
baseline = readExport(fiveModuleFolder,"assemblySorties");
events = readExport(fiveModuleFolder,"events");
eps = readExport(calibrationFolder,"epsSummary");
calibrationCharges = readExport(calibrationFolder,"chargeSummary");
validateattributes(options.rangoAssembly_min,{'numeric'},{'scalar','finite','positive'});
validateattributes(options.rangoInstallationsPerVisit,{'numeric'}, ...
    {'scalar','integer','positive','finite'});
validateattributes(options.rangoWelding_min,{'numeric'},{'scalar','finite','nonnegative'});
validateattributes(options.rangoCooldown_min,{'numeric'},{'scalar','finite','nonnegative'});
assembly_min = options.rangoAssembly_min*options.rangoInstallationsPerVisit;
batchWork_min = assembly_min+options.rangoWelding_min+options.rangoCooldown_min;
if isempty(options.rangoWorkBetweenCharges_min)
    options.rangoWorkBetweenCharges_min = batchWork_min;
end
% A previously saved 90-minute setting must accommodate the full batch.
options.rangoWorkBetweenCharges_min = max(options.rangoWorkBetweenCharges_min,batchWork_min);
validateattributes(options.rangoChargeConnect_min,{'numeric'},{'scalar','finite','nonnegative'});
validateattributes(options.kikiChargeEveryRoundTrips,{'numeric'}, ...
    {'scalar','integer','nonnegative','finite'});
validateattributes(options.taxiDeliveriesToPlot,{'numeric'}, ...
    {'scalar','integer','nonnegative','finite'});
validateattributes(options.rangoWorkBetweenCharges_min,{'numeric'}, ...
    {'scalar','real','finite','>=',batchWork_min});
assert(height(baseline)==5 && isequal(baseline.ModuleIndex,(1:5)'), ...
    'Supply a winter schedule with five completed modules.');
if options.season=="Summer"
    assert(~any(ismember(calibrationCharges.Receiver,["Kiki 2","Rango 2"])), ...
        'Summer calibration requires an uncharged second pair.');
    calibrationTrips = nnz(baseline.Pair==2);
    assert(calibrationTrips>0,'Summer calibration requires completed trips by pair 2.');
else
    assert(isempty(calibrationCharges), ...
        'Use the uncharged two-module winter run to estimate battery withdrawals.');
    calibrationTrips = 1;
end

input = fullfile(fileparts(fileparts(mfilename('fullpath'))),'input');
h = readtable(fullfile(input,'hardware.csv'),'TextType','string');
p = readtable(fullfile(input,'power_modes_ISS.csv'),'TextType','string');
vehicles = ["Kiki 1","Rango 1";"Kiki 2","Rango 2"];
capacity = zeros(2);
draw = zeros(2);
% The saved calibration SoC was generated with the original packs.
calibrationEOL_kWh = 0.80*[26.3872 10.2424];
for pair = 1:2
    [~,hardwareRow] = ismember(vehicles(pair,:),h.Vehicle);
    calibrationPair = pair;
    if options.season=="Summer", calibrationPair = 2; end
    [~,epsRow] = ismember(vehicles(calibrationPair,:),eps.Vehicle);
    capacity(pair,:) = 0.80*h.Battery_kWh(hardwareRow)';
    if options.useBatteryN1, capacity(pair,:) = h.BatteryEOLN1_kWh(hardwareRow)'; end
    draw(pair,:) = calibrationEOL_kWh.*(1-eps.EndSoC_pct(epsRow)'/100)/calibrationTrips;
end
load = @(mode) p.Mean_W(p.Mode==mode)/1000;
kikiSoloRate = 0.85*(3-load("K7"));
rangoRate = 0.85*(1.5-load("R5"));
hostRate = (load("K6")+1.5/0.90)/0.90;
% Match the environmental EPS floor and 15-minute safe-mode reserve.
reserve = 0.65*capacity+[load("K9") load("R6")]*0.25/0.90;
assert(all(capacity-draw>=reserve,'all'), ...
    'A full battery cannot complete the representative round trip above reserve.');
energy = capacity;
atlanteChargeFree_min = 0;
connect_min = options.rangoChargeConnect_min;

replay = events(events.Vehicle=="Taxi",:);
if ~options.respectSunlight, replay = removeSunWaits(replay,"Taxi"); end
handover = replay.End_s(replay.Activity=="Taxi to Atlante handover")/60;
assert(numel(handover)==height(baseline),'Supply a schedule with all Taxi handovers.');
moduleCount = height(baseline);
if options.assumeCargoAvailable, moduleCount = 1; end
count = moduleCount*tripsPerModule;
roundTrips = array2table(zeros(count,11),'VariableNames', ...
    {'Module','RoundTrip','Pair','Start_min','BerthEnd_min','ChargeDelay_min', ...
    'InstallationStart_min','InstallationEnd_min','RangoLeftOnHost','WaitForCargo_min','PortionLoadedInParallel_min'});
charging = table('Size',[0 7], ...
    'VariableTypes',{'double','double','double','double','string','string','string'}, ...
    'VariableNames',{'TripIndex','Pair','ChargeStart_min','RechargeEnd_min','Sender','Receiver','Location'});
siteFree = 0;
campaignEnd = 0;
berth = zeros(2,1);
flightsSinceCharge = zeros(2,1);
residentSince = nan(2,1);
workSinceCharge = zeros(2,1);
openItems = table('Size',[0 5], ...
    'VariableTypes',{'string','double','string','double','double'}, ...
    'VariableNames',{'Vehicle','Epoch_s','Reason','Module','RoundTrip'});
completed = 0;
partialVisit = false;
blockedAtBerth_min = NaN;
for j = 1:count
    module = ceil(j/tripsPerModule);
    trip = j-(module-1)*tripsPerModule;
    pair = 1+mod(j-1,2);
    row = baseline(module,:);
    source = ["Kiki "+row.Pair,"Rango "+row.Pair];
    target = vehicles(pair,:);
    a = row.LoadStart_s;
    b = row.BerthEnd_s;
    e = events(ismember(events.Vehicle,source) & events.Start_s>=a-1e-6 & ...
        events.End_s<=b+1e-6 & startsWith(events.Activity, ...
        ["Assembly "+module+" ","Attached wait","Eclipse wait"]),:);
    e.Start_s = max(e.Start_s-a,0);
    e.End_s = min(e.End_s-a,b-a);
    if ~options.respectSunlight, e = removeSunWaits(e,source(1)); end
    serviceTemplate = e(e.Vehicle==source(1),:);

    resident = isfinite(residentSince(pair));
    leave = options.leaveRangoOnHost;
    if resident
        deploy = contains(e.Activity,"deploy Rango") & e.Vehicle==source(1);
        deployStart = min(e.Start_s(deploy));
        deployEnd = max(e.End_s(deploy));
        e(e.Vehicle==source(2) & e.End_s<=deployEnd+1e-6,:) = [];
        e = compress(e,deployStart,deployEnd);
        e(contains(e.Activity,"deploy Rango"),:) = [];
    end
    work = e.Mode=="R4";
    assert(any(work),'Expected installation in the round-trip template.');
    workStart = min(e.Start_s(work));
    finishing = e.Vehicle==source(2) & ismember(e.Mode,["R4e","R4c"]);
    workEnd = max(e.End_s(work | finishing));
    % Replay resizes the saved batch as one timing block. Use the live scheduler
    % to verify sunlight at the new epochs.
    firstWork = find(work,1);
    e.Activity(firstWork) = regexprep(e.Activity(firstWork),' installation \d+$',' installation');
    e.End_s(firstWork) = workEnd;
    work(firstWork) = false;
    duringWork = e.Vehicle==source(2) & startsWith(e.Activity,"Attached wait before ") & ...
        e.Start_s>=workStart & e.End_s<=workEnd;
    e(work | finishing | duringWork,:) = [];
    work = e.Mode=="R4";
    workDelta = batchWork_min-(workEnd-workStart)/60;
    e = delayAfter(e,workEnd,60*workDelta);
    workEnd = workStart+60*batchWork_min;
    e.End_s(work | contains(e.Activity,"standby during installation")) = workEnd;

    if leave
        retreat = min(e.Start_s(contains(e.Activity,"unloaded departure")));
        recover = contains(e.Activity,"recover Rango");
        e = delayAfter(e,retreat,workStart-retreat);
        standby = contains(e.Activity,"standby during installation");
        e(recover | standby | ...
            (e.Vehicle==source(2) & contains(e.Activity,["unloaded","retained return","retained at Atlante berth"])),:) = [];
        e.End_s(e.Mode=="R4") = workEnd;
    end
    loadAtAtlante = sum(e.End_s(e.Mode=="K3")-e.Start_s(e.Mode=="K3"))/60;
    approach = contains(e.Activity,"loaded terminal arrival") & ...
        ~contains(e.Activity,"unloaded") & e.Vehicle==source(1);
    assert(any(approach),'Missing loaded terminal arrival in assembly template.');
    hostApproachOffset = min(e.Start_s(approach))/60;
    previousFinish = campaignEnd;
    if options.independentKikiPorts
        % Separate port turnaround from the shared host approach reservation.
        available = max(berth(pair),siteFree-hostApproachOffset);
    else
        available = max(berth(pair),siteFree-loadAtAtlante);
    end
    earliest = max(available,handover(module));
    start = earliest;
    demand = max(0,draw(pair,:)+workDelta*[load("K11") load("R4")]/(60*0.90));
    if resident || leave
        % Account for the omitted transport and installation standby using
        % the active modes in this shuttle instead of a carried-pair draw.
        for v = 1:2
            active = e.Vehicle==source(v);
            load_kW = arrayfun(@(mode) load(mode),e.Mode(active));
            demand(v) = sum(load_kW.*max(e.End_s(active)-e.Start_s(active),0))/(3600*0.90);
        end
    end
    % Use measured winter withdrawals as a conservative allowance for shuttles.
    % Also account for Rango's idle load while it remains on the structure.
    demand(2) = demand(2) + (options.rangoWelding_min*(load("R4e")-load("R4")) ...
        + options.rangoCooldown_min*(load("R4c")-load("R4")))/(60*0.90);
    rangoBefore = energy(pair,2);
    if resident
        rangoBefore = rangoBefore-(start+workStart/60-residentSince(pair))*load("R7")/(60*0.90);
    end
    targetEnergy = reserve(pair,2)+demand(2);
    if leave
        % Cover the next two shuttle intervals plus a possible Kiki
        % top-up delay while Rango remains on the structure.
        idle_min = 2*max(e.End_s)/60+45;
        targetEnergy = min(capacity(pair,2),targetEnergy+idle_min*load("R7")/(60*0.90));
    end
    if workSinceCharge(pair)+batchWork_min>options.rangoWorkBetweenCharges_min+1e-7
        % Keep installations intact by servicing Rango immediately before
        % the next block if that block would cross the work limit.
        workEnergy = workSinceCharge(pair)*load("R4")/(60*0.90);
        targetEnergy = min(capacity(pair,2),max(targetEnergy,rangoBefore+workEnergy));
    end
    % Kiki must retain enough energy to return to Atlante after supplying
    % Rango. Limit optional host top-up energy to what a full Kiki can supply.
    maxShared = max(0,(60*(capacity(pair,1)-reserve(pair,1)-demand(1)) ...
        -connect_min*load("K6c")/0.90)/hostRate);
    shared = min(maxShared,60*max(0,targetEnergy-rangoBefore)/rangoRate);
    if options.chargeRangoAfterBatch
        shared = 0; % The follow-up shuttle supplies the full recharge before handover.
    end
    kikiNeed = demand(1)+(shared*hostRate+connect_min*load("K6c")/0.90*(shared>0))/60;
    replayRows = height(replay);
    chargeCount = height(charging);
    portBeforeVisit = atlanteChargeFree_min;
    if options.allowEarlyKikiTopup && energy(pair,1)-kikiNeed<reserve(pair,1)
        topup = ceil(60*(capacity(pair,1)-energy(pair,1))/kikiSoloRate);
        chargeStart = max(berth(pair),atlanteChargeFree_min);
        chargeEnd = chargeStart+topup;
        start = max(earliest,chargeEnd);
        if topup>0
            atlanteChargeFree_min = chargeEnd;
            charging(end+1,:) = {j,pair,chargeStart,chargeEnd,"Atlante",target(1),"Atlante berth"};
            addEvent(target(1),"Recharge at Atlante","K7",chargeStart,chargeEnd);
        end
        energy(pair,1) = capacity(pair,1);
        if resident && start>earliest
            extraDraw = (start-earliest)*load("R7")/(60*0.90);
            rangoBefore = rangoBefore-extraDraw;
            if shared>0
                extra = min(maxShared-shared,60*extraDraw/rangoRate);
                shared = shared+extra;
                kikiNeed = kikiNeed+extra*hostRate/60;
            end
        end
    end
    after = [energy(pair,1)-kikiNeed,min(capacity(pair,2),rangoBefore+shared*rangoRate/60)-demand(2)];
    pendingWork = workSinceCharge(pair)*(shared<=0)+batchWork_min;
    reason = "";
    blockedVehicle = target(2);
    if rangoBefore<reserve(pair,2)
        reason = "Rango would reach reserve before Kiki arrives.";
    elseif pendingWork>options.rangoWorkBetweenCharges_min+1e-9
        reason = "Kiki cannot recharge Rango before the assembly work limit.";
    elseif after(1)<reserve(pair,1)-1e-9
        blockedVehicle = target(1);
        reason = "Kiki would reach reserve before returning to Atlante.";
    elseif after(2)<reserve(pair,2)-1e-9
        reason = "Rango would reach reserve during this host visit.";
    end
    if reason~=""
        replay = replay(1:replayRows,:);
        charging = charging(1:chargeCount,:);
        atlanteChargeFree_min = portBeforeVisit;
        openItems(end+1,:) = {blockedVehicle,start*60,reason,module,trip};
        fprintf('Module %d trip %d blocked: %s\n',module,trip,reason);
        break;
    end
    host = start+workStart/60;
    if resident
        receive = min(e.Start_s(e.Mode=="R2"))/60+start;
        addEvent(target(2),"Rango attached standby on host","R7",residentSince(pair),receive);
    end
    if shared>0
        % Work and any departure wait until Kiki finishes the stationary host service.
        span = connect_min+shared;
        e = delayAfter(e,workStart,60*span);
        addEvent(target(1),"Kiki attached at host charging Rango","K6",host,host+span);
        addEvent(target(2),"Rango charging from Kiki at host","R5",host+connect_min,host+span);
        charging(end+1,:) = {j,pair,host+connect_min,host+span,target(1),target(2),"Host structure"};
    end
    workSinceCharge(pair) = pendingWork;
    work = e.Mode=="R4";
    installStart = start+e.Start_s(work)/60;
    installEnd = start+e.End_s(work)/60;
    hostRelease = installEnd;
    followupBlocked = false;
    flightsSinceCharge(pair) = flightsSinceCharge(pair)+1;
    if options.chargeRangoAfterBatch
        afterFirstTrip = after;
        beforeFollowupEvents = height(replay);
        beforeFollowupCharges = height(charging);
        portBeforeFollowup = atlanteChargeFree_min;
        % Return to Atlante, then fly a second shuttle with the next box.
        % Its handover stages cargo for a later batch, without counting more installations here.
        service = serviceTemplate;
        remove = contains(service.Activity,["deploy Rango","during installation","recover Rango"]);
        for i = flip(find(remove))'
            service = compress(service,service.Start_s(i),service.End_s(i));
        end
        service(remove,:) = [];
        service = service(service.End_s>service.Start_s,:);
        loaded = contains(service.Activity,"loaded terminal arrival") & ~contains(service.Activity,"unloaded");
        receive = service.Mode=="K5" & contains(service.Activity,"handover to Rango");
        receiveOffset = min(service.Start_s(receive))/60;
        rendezvous = min(service.Start_s(loaded));
        baseServiceEnergy = sum(arrayfun(@(mode) load(mode),service.Mode).* ...
            (service.End_s-service.Start_s))/(3600*0.90);
        standbyRate = load("R7")/0.90;
        firstBerth = start+max(e.End_s(e.Vehicle==source(1)))/60;
        serviceStart = max(firstBerth,installEnd-rendezvous/60);
        connectAt = serviceStart+receiveOffset;
        rangoAtCharge = after(2)-(connectAt+connect_min-installEnd)*standbyRate/60;
        postCharge = 60*max(0,capacity(pair,2)-rangoAtCharge)/rangoRate;
        serviceEnergy = baseServiceEnergy+(postCharge*hostRate+connect_min*load("K6c")/0.90)/60;
        atInterval = scheduledTopup(pair);
        shortfall = reserve(pair,1)+serviceEnergy-after(1);
        if ~atInterval && ~options.allowEarlyKikiTopup && shortfall>1e-9
            followupBlocked = true;
            blockedAtBerth_min = firstBerth;
            openItems(end+1,:) = {target(1),firstBerth*60, ...
                sprintf('Second round trip would miss Kiki reserve by %.2f kWh. Early charging is disabled.',shortfall), ...
                module,trip};
        elseif atInterval || shortfall>1e-9
            topup = 60*(capacity(pair,1)-after(1))/kikiSoloRate;
            chargeStart = max(firstBerth,atlanteChargeFree_min);
            chargeEnd = chargeStart+topup;
            serviceStart = max(serviceStart,chargeEnd);
            if topup>0
                atlanteChargeFree_min = chargeEnd;
                addEvent(target(1),"Recharge at Atlante before next box","K7",chargeStart,chargeEnd);
                charging(end+1,:) = {j,pair,chargeStart,chargeEnd,"Atlante",target(1),"Atlante berth"};
            end
            after(1) = capacity(pair,1);
            if atInterval, flightsSinceCharge(pair) = 0; end
        end
        if ~followupBlocked
            connectAt = serviceStart+receiveOffset;
            rangoAtCharge = after(2)-(connectAt+connect_min-installEnd)*standbyRate/60;
            postCharge = 60*max(0,capacity(pair,2)-rangoAtCharge)/rangoRate;
            duration = connect_min+postCharge;
            chargeEnd = connectAt+duration;
            serviceEnergy = baseServiceEnergy+(postCharge*hostRate+connect_min*load("K6c")/0.90)/60;
            after(1) = after(1)-serviceEnergy;
            receive_min = sum(service.End_s(receive)-service.Start_s(receive))/60;
            after(2) = capacity(pair,2)-receive_min*load("R2")/(60*0.90);
            margin = [after(1),min(rangoAtCharge,after(2))]-reserve(pair,:);
            if any(margin< -1e-9)
                replay = replay(1:beforeFollowupEvents,:);
                charging = charging(1:beforeFollowupCharges,:);
                atlanteChargeFree_min = portBeforeFollowup;
                [~,low] = min(margin);
                reason = sprintf(['Full Rango recharge and cargo handover would miss %s reserve by %.2f kWh. ' ...
                    'The requested host recharge is %.1f min.'],target(low),-margin(low),postCharge);
                openItems(end+1,:) = {target(low),firstBerth*60, ...
                    reason,module,trip};
                after = afterFirstTrip;
                if atInterval, flightsSinceCharge(pair) = options.kikiChargeEveryRoundTrips; end
                followupBlocked = true;
                blockedAtBerth_min = firstBerth;
            end
        end
        if ~followupBlocked
            receiveEnd = serviceStart+max(service.End_s(receive))/60+duration;
            addEvent(target(2),"Rango attached standby on host","R7",installEnd,connectAt+connect_min);
            addEvent(target(1),"Kiki attached at host charging Rango","K6",connectAt,chargeEnd);
            addEvent(target(2),"Rango charging from Kiki at host","R5",connectAt+connect_min,chargeEnd);
            charging(end+1,:) = {j,pair,connectAt+connect_min,chargeEnd,target(1),target(2),"Host structure"};
            addEvent(target(2),"Rango receive next "+options.rangoInstallationsPerVisit+ ...
                " assembly items","R2",chargeEnd,receiveEnd);
            hostRelease = receiveEnd;
            service = delayAfter(service,receiveOffset*60,60*duration);
            service.Activity = service.Activity+" (next box shuttle)";
            offset = 60*(serviceStart-start);
            service.Start_s = service.Start_s+offset;
            service.End_s = service.End_s+offset;
            e = [e;service]; %#ok<AGROW>
            workSinceCharge(pair) = 0;
            flightsSinceCharge(pair) = flightsSinceCharge(pair)+1;
        end
    end
    energy(pair,:) = after;
    finish = start+max(e.End_s(e.Vehicle==source(1)))/60;
    berth(pair) = finish;
    if scheduledTopup(pair)
        topup = 60*max(0,capacity(pair,1)-energy(pair,1))/kikiSoloRate;
        if topup>0
            chargeStart = max(finish,atlanteChargeFree_min);
            berth(pair) = chargeStart+topup;
            atlanteChargeFree_min = berth(pair);
            addEvent(target(1),"Recharge at Atlante after round trips","K7",chargeStart,berth(pair));
            charging(end+1,:) = {j,pair,chargeStart,berth(pair),"Atlante",target(1),"Atlante berth"};
        end
        energy(pair,1) = capacity(pair,1);
        flightsSinceCharge(pair) = 0;
    end
    residentSince(pair) = NaN;
    if leave, residentSince(pair) = hostRelease; end
    roundTrips(j,:) = {module,trip,pair,start,finish,start-earliest,installStart,installEnd,leave, ...
        max(0,handover(module)-available),max(0,min(loadAtAtlante,previousFinish-start))};
    if options.independentKikiPorts
        exit = contains(e.Activity,"unloaded departure") & e.Vehicle==source(1);
        assert(any(exit),'Missing host departure in assembly template.');
        siteFree = max(start+max(e.End_s(exit))/60,installEnd);
    else
        siteFree = max(finish,installEnd);
    end
    campaignEnd = max([campaignEnd,berth(pair),installEnd]);
    for v = 1:2
        e.Vehicle(e.Vehicle==source(v)) = target(v);
    end
    carried = e.Vehicle==target(2) & e.Mode=="R8";
    e.Activity(carried) = "Carried by Kiki";
    e.SunRequired(carried) = false;
    onHostStandby = e.Vehicle==target(2) & e.Mode=="R7";
    e.Activity(onHostStandby) = "Rango attached standby on host";
    e.SunRequired(onHostStandby) = false;
    e.Start_s = e.Start_s+60*start;
    e.End_s = e.End_s+60*start;
    installation = e(e.Mode=="R4",:);
    e(e.Mode=="R4",:) = [];
    blocks = repmat(installation,options.rangoInstallationsPerVisit,1);
    offsets = (0:options.rangoInstallationsPerVisit-1)'*options.rangoAssembly_min*60;
    blocks.Activity = installation.Activity+" "+string((1:height(blocks))');
    blocks.Start_s = installation.Start_s+offsets;
    blocks.End_s = blocks.Start_s+options.rangoAssembly_min*60;
    e = [e;blocks];
    finishWork = installation.Start_s+assembly_min*60;
    finishing = repmat(installation,2,1);
    finishing.Mode = ["R4e";"R4c"];
    finishing.Activity = ["Rango welding";"Rango weld cooldown"];
    finishing.Start_s = finishWork+[0;options.rangoWelding_min]*60;
    finishing.End_s = finishing.Start_s+[options.rangoWelding_min;options.rangoCooldown_min]*60;
    finishing.SunRequired(2) = false;
    e = [e;finishing];
    replay = [replay;e(e.End_s>e.Start_s,:)]; %#ok<AGROW>
    completed = j;
    if followupBlocked
        partialVisit = true;
        if options.taxiDeliveriesToPlot>0
            endOfView = handover(min(options.taxiDeliveriesToPlot,numel(handover)));
        else
            endOfView = max(handover);
        end
        addEvent(target(1),"Wait at Atlante for a reserve-feasible transfer", ...
            "KB",max(blockedAtBerth_min,berth(pair)),endOfView);
        break;
    end
end
for pair = find(isfinite(residentSince))'
    standbyLimit = residentSince(pair)+max(0,energy(pair,2)-reserve(pair,2))*60*0.90/load("R7");
    addEvent(vehicles(pair,2),"Rango attached standby on host","R7",residentSince(pair), ...
        min([max([campaignEnd;openItems.Epoch_s/60]),standbyLimit]));
end
roundTrips = roundTrips(1:completed,:);
comparison = table(count,completed-partialVisit,campaignEnd/1440,sum(roundTrips.ChargeDelay_min),height(charging), ...
    sum(charging.Location=="Host structure"),sum(roundTrips.InstallationEnd_min-roundTrips.InstallationStart_min), ...
    'VariableNames',{'ScreenRoundTrips','CompletedRoundTrips','ScreenCompletion_days','AtlanteChargeDelay_min', ...
    'RechargeSessions','RangoHostCharges','RangoInstallation_min'});
disp(comparison);
charging.TargetSoC_pct = nan(height(charging),1);
if options.chargeRangoAfterBatch
    charging.TargetSoC_pct(charging.Location=="Host structure") = 100;
end
deliveryCapacity = table();
for module = 1:min(moduleCount,numel(handover)-1)
    rows = roundTrips(roundTrips.Module==module,:);
    if partialVisit && roundTrips.Module(end)==module, rows(end,:) = []; end
    complete = max(rows.BerthEnd_min,rows.InstallationEnd_min);
    cutoff = handover(module+1);
    slack = NaN;
    if height(rows)==tripsPerModule, slack = cutoff-max(complete); end
    line = table(module,tripsPerModule,nnz(complete<=cutoff),slack, ...
        sum(rows.ChargeDelay_min), 'VariableNames',{'Module','ScheduledTrips', ...
        'TripsBeforeNextHandover','SlackToNextHandover_min','ChargeDelay_min'});
    deliveryCapacity = [deliveryCapacity;line]; %#ok<AGROW>
end
plotCase = options.season;
if ~options.respectSunlight, plotCase = plotCase+" (sunlight waits removed)"; end
out = struct('events',replay,'roundTrips',roundTrips,'charging',charging, ...
    'handover_min',handover,'season',plotCase,'openItems',openItems, ...
    'assumeCargoAvailable',options.assumeCargoAvailable, ...
    'taxiDeliveriesToPlot',options.taxiDeliveriesToPlot,'requestedVisitsPerModule',tripsPerModule, ...
    'partialVisit',partialVisit);
timeline = sortrows(replay(:,{'Vehicle','Activity','Mode','Start_s','End_s'}),'Start_s');
timeline.Duration_min = (timeline.End_s-timeline.Start_s)/60;

    function addEvent(vehicle,activity,mode,start,finish)
        if finish<=start, return; end
        event = events(1,:);
        event.Vehicle = vehicle;
        event.Activity = activity;
        event.Mode = mode;
        event.Start_s = start*60;
        event.End_s = finish*60;
        event.SunRequired = false;
        event.DeltaV_mps = 0;
        replay = [replay;event];
    end

    function due = scheduledTopup(pair)
        due = options.kikiChargeEveryRoundTrips>0 && ...
            flightsSinceCharge(pair)>=options.kikiChargeEveryRoundTrips;
    end
end

function events = removeSunWaits(events,vehicle)
waits = startsWith(events.Activity,["Attached wait","Eclipse wait"]);
rows = find(waits & events.Vehicle==vehicle);
for i = flip(rows)'
    events = compress(events,events.Start_s(i),events.End_s(i));
end
events(waits,:) = [];
events.SunRequired(:) = false;
end

function events = compress(events,first,last)
events.Start_s = events.Start_s-min(max(events.Start_s-first,0),last-first);
events.End_s = events.End_s-min(max(events.End_s-first,0),last-first);
end

function events = delayAfter(events,cut,delta)
events.Start_s(events.Start_s>=cut-1e-7) = events.Start_s(events.Start_s>=cut-1e-7)+delta;
events.End_s(events.End_s>cut+1e-7) = events.End_s(events.End_s>cut+1e-7)+delta;
end
