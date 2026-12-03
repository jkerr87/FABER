%% Setup
cd('C:/Users/Jessica/Desktop/ASMAD')
addpath('Environment/SunlightEclipseRPO')

results = 'C:/Users/Jessica/Documents/ChatGPT/Jess/ASMAD_Environment_Study';

if ~exist('budget','var')
    budget = [];
end

% Use false to restore the five-delivery live sweep and PNG export.
quickPreview = true;
useLiveDutyCycle = true;
runGMATEclipseCases = true;  % Set false for the original February/June comparison.
gmatCaseFilter = strings(0,1);  % Empty runs all cases. Example: "SSO no-eclipse".
ignoreAtlanteReserveForPlots = true;  % Preview only. Set false for nominal EPS validation.
kikiDepartureDelays_min = 0:30:120;
allowKikiAttachedWaits = true;  % Set false for the zero-attached-wait sensitivity case.
compareSunlitKikiStart = false;  % Also search for a shifted ISS start with zero attached waits.
kikiStartShiftSearch_min = 0:10:90;
rangoChargePolicy = "full";  % Use "full" for the 100% requirement.
rangoStandbyAllowance_min = 480;

% Per delivered cargo batch, shared by the two alternating Kiki–Rango pairs.
installationsPerRango = 3;
installationsPerVisit = 3;  % Set to 1 for three separate shuttle visits per pair.
visitsPerDelivery = 2*(installationsPerRango/installationsPerVisit);
chargeRangoAfterBatch = visitsPerDelivery==2;

% Extend the saved duty cycle with cargo already available at Atlante.
assumeReplayCargoAvailable = true;
replayBatchesPerRango = 3;
kikiChargeEveryRoundTrips = 1;
allowEarlyKikiTopup = false;
compareWinterWithoutSunlightWaits = false;
winterTaxiDeliveriesToPlot = 4;
replayVisits = visitsPerDelivery;

if assumeReplayCargoAvailable
    replayVisits = visitsPerDelivery*replayBatchesPerRango;
end

cfg = struct('cluster',"ISS",'useGMAT',true,'makePlots',true, ...
    'sunlightRpoTrials',30,'sunlightRpoSearchLimit',3, ...
    'taxiDepartureSearch_min',[0 30 60], ...
    'sweepHoldStrategies',[1 2; 2 2],'exportPNG',~quickPreview, ...
    'assemblyPair',[1 2],'assemblyPairStagger_min',"chargePlusHalfRPO",'independentKikiPorts',true, ...
    'assemblyVisitsPerDelivery',visitsPerDelivery, ...
    'rangoInstallationsPerVisit',installationsPerVisit,'rangoAssembly_min',30, ...
    'rangoWelding_min',9,'rangoCooldown_min',2,'useBatteryN1',true, ...
    'installationRequiresSun',true,'allowKikiAttachedWaits',allowKikiAttachedWaits, ...
    'rangoRechargeBeforeHandover',useLiveDutyCycle, ...
    'rangoServiceByDeadline',useLiveDutyCycle && chargeRangoAfterBatch, ...
    'ignoreAtlanteReserveForPlots',ignoreAtlanteReserveForPlots, ...
    'assemblyBerth_min',5,'kikiLoad_min',5,'kikiHandover_min',5,'rangoChargeConnect_min',5, ...
    'chargeRangoAfterBatch',chargeRangoAfterBatch,'allowEarlyKikiTopup',allowEarlyKikiTopup, ...
    'kikiChargeAfterEveryRoundTrip',kikiChargeEveryRoundTrips==1);

options = struct('respectSunlight',true, ...
    'leaveRangoOnHost',true, ...
    'independentKikiPorts',true, ...
    'rangoAssembly_min',cfg.rangoAssembly_min, ...
    'rangoWelding_min',cfg.rangoWelding_min,'rangoCooldown_min',cfg.rangoCooldown_min, ...
    'useBatteryN1',cfg.useBatteryN1,'rangoChargeConnect_min',cfg.rangoChargeConnect_min, ...
    'rangoInstallationsPerVisit',installationsPerVisit, ...
    'chargeRangoAfterBatch',chargeRangoAfterBatch, ...
    'rangoWorkBetweenCharges_min',3*cfg.rangoAssembly_min, ...
    'assumeCargoAvailable',assumeReplayCargoAvailable, ...
    'kikiChargeEveryRoundTrips',kikiChargeEveryRoundTrips, ...
    'allowEarlyKikiTopup',allowEarlyKikiTopup, ...
    'makePlots',true, ...
    'exportPNG',false);

suffix = "";
if quickPreview
    cfg.sunlightRpoSearchLimit = 1;
    cfg.taxiDepartureSearch_min = [0 30];
    cfg.sweepHoldStrategies = [1 2];  % Allow up to two adaptive Kiki hold points.
    % Include Taxi's next carrier while the first carrier is being assembled.
    cfg.retrievals = struct('moduleId',{"A","B"}, ...
        'phaseAngle_deg',{20,17.5},'cargoCount',{1,1});
    cfg.assemblyModuleIndices = 1;
    suffix = "_Quick";
end
if useLiveDutyCycle
    cfg.kikiDepartureSearch_min = kikiDepartureDelays_min;
    cfg.rangoChargePolicy = rangoChargePolicy;
    cfg.rangoStandbyAllowance_min = rangoStandbyAllowance_min;
    cfg.assemblyVisitsPerDelivery = replayVisits;
end

%% TO RUN SUNLIGHT/ECLIPSE RPO + PLOTS
if runGMATEclipseCases
    assert(useLiveDutyCycle,'GMAT eclipse cases require the live duty cycle.');
    cfg.maxDays = 7;
    if ~quickPreview, cfg.maxDays = 21; end
    if ~allowKikiAttachedWaits, suffix = suffix+"_NoKikiAttachedWaits"; end
    [eclipseCases,eclipseStudies] = run_PM4_eclipse_cases( ...
        fullfile(results,"PM4_GMAT_Eclipse_Cases"+suffix),budget,cfg,true,gmatCaseFilter);
    disp(eclipseCases);
    if compareSunlitKikiStart
        shiftedCfg = cfg;
        shiftedCfg.allowKikiAttachedWaits = false;
        shiftedCfg.kikiStartShiftSearch_min = kikiStartShiftSearch_min;
        [shiftedCases,shiftedStudies] = run_PM4_eclipse_cases( ...
            fullfile(results,"PM4_ISS_SunlitKikiStart"+suffix),budget,shiftedCfg,true,"ISS max-max");
        disp(shiftedCases);
    end
    return;
end
cfg.epochUTC = datetime(2038,2,1,'TimeZone','UTC');  % Winter
[rpoWinter,budget] = MA_main(fullfile(results,"RPO_Sunlight_Winter"+suffix),budget,cfg);

cfg.epochUTC = datetime(2038,6,21,'TimeZone','UTC'); % Summer
[rpoSummer,budget] = MA_main(fullfile(results,"RPO_Sunlight_Summer"+suffix),budget,cfg);


%% TO RUN DUTY CYCLE
if useLiveDutyCycle
    if ~exist('rpoWinter','var') || ~isfield(rpoWinter,'kikiDepartureTrials') || ...
            ~isfield(rpoWinter.options,'rangoChargePolicy') || ...
            rpoWinter.options.rangoChargePolicy~=rangoChargePolicy || ...
            rpoWinter.options.rangoStandbyAllowance_min~=rangoStandbyAllowance_min || ...
            ~isscalar(rpoWinter.figures) || ~isgraphics(rpoWinter.figures,'figure') || ...
            isempty(findobj(rpoWinter.figureTabs,'Tag','Environment_Assembly_Duty_Cycle_1'))
        cfg.epochUTC = datetime(2038,2,1,'TimeZone','UTC');
        [rpoWinter,budget] = MA_main(fullfile(results,"RPO_Sunlight_Winter"+suffix),budget,cfg);
    end
    
    if ~exist('rpoSummer','var') || ~isfield(rpoSummer,'kikiDepartureTrials') || ...
            ~isfield(rpoSummer.options,'rangoChargePolicy') || ...
            rpoSummer.options.rangoChargePolicy~=rangoChargePolicy || ...
            rpoSummer.options.rangoStandbyAllowance_min~=rangoStandbyAllowance_min || ...
            ~isscalar(rpoSummer.figures) || ~isgraphics(rpoSummer.figures,'figure') || ...
            isempty(findobj(rpoSummer.figureTabs,'Tag','Environment_Assembly_Duty_Cycle_1'))
        cfg.epochUTC = datetime(2038,6,21,'TimeZone','UTC');
        [rpoSummer,budget] = MA_main(fullfile(results,"RPO_Sunlight_Summer"+suffix),budget,cfg);
    end

    winter = rpoWinter;
    summer = rpoSummer;

    for seasonalStudy = {winter,summer}
        result = seasonalStudy{1};
        tab = findobj(result.figureTabs,'Tag','Environment_Assembly_Duty_Cycle_1');
        if ~isscalar(tab)
            tab = findobj(result.figureTabs,'Tag','Environment_EPS_Duty_Cycle');
        end
        if isscalar(tab), tab.Parent.SelectedTab = tab; end
        result.figures.Visible = 'on';
        figure(result.figures);
    end
    disp(winter.kikiDepartureTrials);
    disp(summer.kikiDepartureTrials);
else
options.season = "Winter";
winterOptions = options;
winterOptions.taxiDeliveriesToPlot = winterTaxiDeliveriesToPlot;
winter = main_FABER_kiki_winter(fullfile(results,"Host_Duty_Winter"+suffix), ...
    [], [], results, replayVisits, winterOptions);

options.season = "Summer";
summer = main_FABER_kiki_winter(fullfile(results,"Host_Duty_Summer"+suffix), ...
    [], [], results, replayVisits, options);

if compareWinterWithoutSunlightWaits
    noWaitOptions = options;
    noWaitOptions.season = "Winter";
    noWaitOptions.respectSunlight = false;
    winterNoWait = main_FABER_kiki_winter(fullfile(results,"Host_Duty_Winter_No_Waits"+suffix), ...
        [], [], results, replayVisits, noWaitOptions);
    winterTimingComparison = table(["Saved sunlight waits";"Sunlight waits removed"], ...
        [winter.comparison.CompletedRoundTrips;winterNoWait.comparison.CompletedRoundTrips], ...
        [winter.deliveryCapacity.SlackToNextHandover_min(1); ...
        winterNoWait.deliveryCapacity.SlackToNextHandover_min(1)], ...
        'VariableNames',{'TimingCase','CompletedAssemblyVisits','SlackToNextHandover_min'});
    disp(winterTimingComparison);
end
end
