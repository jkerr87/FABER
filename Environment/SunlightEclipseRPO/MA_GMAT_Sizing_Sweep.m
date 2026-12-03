function cases = MA_GMAT_Sizing_Sweep(outputFolder,budget,epochs,cfg)
% Run live PM4 duty cycles at supplied GMAT epochs and export sizing bounds.
% With no epochs supplied, test midnight UTC on every date with a full horizon.
if nargin<2, budget = []; end
if nargin<3, epochs = []; end
if nargin<4, cfg = struct(); end
defaults = struct('cluster',"ISS",'maxDays',7,'sunlightRpoTrials',30, ...
    'sunlightRpoSearchLimit',1,'taxiDepartureSearch_min',[0 30], ...
    'sweepHoldStrategies',[1 2],'assemblyModuleIndices',1, ...
    'assemblyVisitsPerDelivery',6,'assemblyPairStagger_min',"chargePlusHalfRPO", ...
    'independentKikiPorts',true,'kikiDepartureSearch_min',0:30:120, ...
    'kikiChargeAfterEveryRoundTrip',true,'allowEarlyKikiTopup',false, ...
    'chargeRangoAfterBatch',true,'rangoChargePolicy',"full",'rangoRechargeBeforeHandover',true, ...
    'installationRequiresSun',true,'kikiLoad_min',5, ...
    'ignoreAtlanteReserveForPlots',true);
for field = string(fieldnames(defaults))'
    if ~isfield(cfg,field), cfg.(field) = defaults.(field); end
end
if ~isfield(cfg,'retrievals')
    cfg.retrievals = struct('moduleId',{"A","B"},'phaseAngle_deg',{20,17.5},'cargoCount',{1,1});
end
cfg.useGMAT = true;
cfg.useToolbox = false;
cfg.makePlots = false;
cfg.exportPNG = false;
yearStart = datetime(2038,1,1,'TimeZone','UTC');
lastStart = datetime(2039,1,1,'TimeZone','UTC')-days(cfg.maxDays);
if isempty(epochs), epochs = yearStart:days(1):lastStart; end
epochs.TimeZone = 'UTC';
epochs = unique(epochs(:));
assert(all(epochs>=yearStart & epochs<=lastStart), ...
    'Every epoch must have its full propagation horizon inside the 2038 GMAT export.');
if ~isfolder(outputFolder), mkdir(outputFolder); end
envFolder = fileparts(fileparts(mfilename('fullpath')));
hardware = readtable(fullfile(envFolder,'input','hardware.csv'),'TextType','string');
kiki = find(startsWith(hardware.Vehicle,"Kiki"));
rango = find(startsWith(hardware.Vehicle,"Rango"));
assert(numel(kiki)==2 && numel(rango)==2,'Expected two Kikis and two Rangos in hardware.csv.');

cases = table();
for i = 1:numel(epochs)
    cfg.epochUTC = epochs(i);
    epochLabel = string(epochs(i),'yyyyMMdd_HHmmss');
    fprintf('GMAT sizing epoch %d/%d: %s UTC\n',i,numel(epochs),epochLabel);
    folder = fullfile(outputFolder,string(cfg.cluster)+"_"+epochLabel);
    row = table(epochs(i),string(cfg.cluster),cfg.ignoreAtlanteReserveForPlots, ...
        NaN,NaN,false,NaN,NaN,NaN,NaN,NaN,NaN,"", ...
        'VariableNames',{'EpochUTC','Cluster','AtlanteReserveWaived','TaxiDeliveries', ...
        'AcceptedVisits','FleetEPSPass','MaxOutboundRPO_min','MaxReturnRPO_min', ...
        'KikiDraw_kWh','RangoDraw_kWh','KikiInstalledLowerBound_kWh', ...
        'RangoInstalledLowerBound_kWh','FirstIssue'});
    try
        [study,budget] = MA_main(folder,budget,cfg);
        row.TaxiDeliveries = nnz(study.retrievalSummary.Status=="Delivered");
        row.AcceptedVisits = height(study.assemblySorties);
        row.FleetEPSPass = all(study.epsSummary.Pass);
        if ~isempty(study.openItems)
            row.FirstIssue = study.openItems.Vehicle(1)+": "+study.openItems.Reason(1);
        end
        [outbound,inbound] = longestRPO(study.events);
        row.MaxOutboundRPO_min = outbound;
        row.MaxReturnRPO_min = inbound;
        if row.AcceptedVisits>0
            draw = study.eps.EOL-min(study.eps.E,[],1);
            safeReserve = min(study.eps.E,[],1)-study.eps.Emin-study.epsSummary.MinReserveMargin_kWh';
            conversion = (study.eps.EOL./hardware.Battery_kWh').*hardware.MaxDoD';
            installed = (draw+safeReserve)./conversion;
            row.KikiDraw_kWh = max(draw(kiki));
            row.RangoDraw_kWh = max(draw(rango));
            row.KikiInstalledLowerBound_kWh = max(installed(kiki));
            row.RangoInstalledLowerBound_kWh = max(installed(rango));
        end
    catch err
        row.FirstIssue = string(err.message);
        warning('FABER:GMATSizingCase','%s UTC: %s',epochLabel,err.message);
    end
    cases = [cases;row]; %#ok<AGROW>
    writetable(cases,fullfile(outputFolder,'GMAT_Sizing_Cases.csv'));
end
end

function [outbound,inbound] = longestRPO(events)
% Pair each terminal arrival with its last matching departure.
outbound = NaN;
inbound = NaN;
arrivals = events(startsWith(events.Vehicle,"Kiki ") & ...
    endsWith(events.Activity," terminal arrival"),:);
for j = 1:height(arrivals)
    arrival = arrivals(j,:);
    prefix = extractBefore(arrival.Activity," terminal arrival");
    departures = events.Start_s(events.Vehicle==arrival.Vehicle & ...
        events.Activity==prefix+" departure" & events.Start_s<=arrival.Start_s);
    if isempty(departures), continue; end
    elapsed = (arrival.End_s-max(departures))/60;
    if endsWith(prefix," unloaded")
        inbound = max([inbound elapsed],[],'omitnan');
    else
        outbound = max([outbound elapsed],[],'omitnan');
    end
end
end
