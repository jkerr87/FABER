function [cases,studies] = run_PM4_eclipse_cases(outputFolder,budget,cfg,runCases,caseFilter)
% Rank reference eclipse windows, then recompute shadows on live Phase A tracks.
if nargin<4, runCases = true; end
if nargin<5, caseFilter = strings(0,1); end
caseFilter = string(caseFilter);
yearStart = datetime(2038,1,1,'TimeZone','UTC');
folder = fullfile(fileparts(fileparts(mfilename('fullpath'))),'ASV_SAA_Results');
epochs = yearStart+days((0:floor(365-cfg.maxDays))');
assert(~isempty(epochs),'No full study window fits in the 2038 GMAT export.');
if ~isfolder(outputFolder), mkdir(outputFolder); end
cases = table();
for cluster = ["ISS","SSO"]
    windows = rankWindows(folder,cluster,epochs,cfg.maxDays);
    cases = [cases;windows]; %#ok<AGROW>
end
if ~isempty(caseFilter)
    labels = cases.Cluster+" "+cases.Case;
    assert(all(ismember(caseFilter,labels)),'Unknown PM4 eclipse case in the filter.');
    cases = cases(ismember(labels,caseFilter),:);
end
cases.TaxiDeliveries = nan(height(cases),1);
cases.AcceptedVisits = nan(height(cases),1);
cases.AtlanteUmbra_min = nan(height(cases),1);
cases.KikiUmbra_min = nan(height(cases),1);
cases.KikiLongestShadow_min = nan(height(cases),1);
cases.KikiMaxOutboundToF_min = nan(height(cases),1);
cases.KikiMaxReturnToF_min = nan(height(cases),1);
cases.KikiMaxOutboundToFWithAttachedWait_min = nan(height(cases),1);
cases.KikiMaxReturnToFWithAttachedWait_min = nan(height(cases),1);
cases.KikiMaxInFlightHoldPerLeg_min = nan(height(cases),1);
cases.KikiMaxEclipseHoldPerLeg_min = nan(height(cases),1);
cases.KikiMaxSingleHold_min = nan(height(cases),1);
cases.KikiMaxAttachedWaitBeforeLeg_min = nan(height(cases),1);
cases.KikiMaxAttachedEclipseWaitBeforeLeg_min = nan(height(cases),1);
cases.RunStatus = repmat("Selected",height(cases),1);
cases.FirstIssue = strings(height(cases),1);
summaryFile = fullfile(outputFolder,'PM4_Eclipse_Case_Summary.csv');
writetable(cases,summaryFile);
studies = cell(height(cases),1);
if ~runCases, return; end

if isempty(budget)
    seed = struct('captureWait_min',45,'handoverWait_min',10,'veicLoading_min',5);
else
    seed = budget.cfg;
end
seed.N_RPO_MC = cfg.sunlightRpoTrials;
seed.runAnnualSK = false;
seed.includeMomentumUnloading = false;
seed.vehicleBudgetFolder = '';
seed.vehicleReportWorkbook = "";
for j = 1:height(cases)
    label = cases.Cluster(j)+" "+cases.Case(j);
    fprintf('PM4 eclipse case %d/%d: %s, %s\n',j,height(cases),label,string(cases.EpochUTC(j)));
    phase = seed;
    phase.h_target_km = cases.ReferenceAltitude_km(j);
    phase.i_target_deg = cases.ReferenceInclination_deg(j);
    phase.outboundAtlanteRAAN_deg = cases.ReferenceRAAN_deg(j);
    phase.outboundDepartureArgumentOfLatitude_deg = cases.ReferenceArgumentOfLatitude_deg(j);
    if cases.Cluster(j)=="SSO"
        phase.hClientSpread_km = 72.84;
        phase.iClientSpread_deg = 0.31;
    else
        defaults = FABER_phaseA_defaults();
        phase.hClientSpread_km = defaults.hClientSpread_km;
        phase.iClientSpread_deg = defaults.iClientSpread_deg;
    end
    options = cfg;
    options.cluster = cases.Cluster(j);
    options.epochUTC = cases.EpochUTC(j);
    options.caseLabel = label;
    options.useGMAT = true;
    try
        caseBudget = MA_vehicle_budget_phaseA(phase);
        caseFolder = fullfile(outputFolder,cases.Cluster(j)+"_"+cases.Case(j));
        study = MA_main(caseFolder,caseBudget,options);
        cases.TaxiDeliveries(j) = nnz(study.retrievalSummary.Status=="Delivered");
        cases.AcceptedVisits(j) = height(study.assemblySorties);
        cases.AtlanteUmbra_min(j) = study.lightingSummary.Umbra_min(study.lightingSummary.Vehicle=="Atlante");
        cases.KikiUmbra_min(j) = max(study.lightingSummary.Umbra_min(startsWith(study.lightingSummary.Vehicle,"Kiki")));
        cases.KikiLongestShadow_min(j) = 0;
        if ~isempty(study.eclipseIntervals)
            kikiShadow = study.eclipseIntervals.Duration_min(startsWith(study.eclipseIntervals.Vehicle,"Kiki"));
            cases.KikiLongestShadow_min(j) = max([0;kikiShadow]);
        end
        legs = kikiLegTiming(study.events,study.assemblySorties);
        study.kikiLegTiming = legs;
        writetable(legs,fullfile(caseFolder,'PM4_Kiki_Leg_Timing.csv'));
        fprintf('\n%s | Kiki leg timing in minutes\n',label);
        if isempty(legs)
            fprintf('No completed Kiki RPO legs.\n');
        else
            disp(legs(:,{'Visit','Vehicle','Leg','ToF_min','ToFWithAttachedWait_min', ...
                'Moving_min','AttachedWaitBeforeHandover_min', ...
                'InFlightHold_min','EclipseHold_min','AttachedWaitBeforeLeg_min', ...
                'AttachedEclipseWaitBeforeLeg_min'}));
            cases.KikiMaxOutboundToF_min(j) = max([NaN;legs.ToF_min(legs.Direction=="Outbound")],[],'omitnan');
            cases.KikiMaxReturnToF_min(j) = max([NaN;legs.ToF_min(legs.Direction=="Return")],[],'omitnan');
            cases.KikiMaxOutboundToFWithAttachedWait_min(j) = ...
                max([NaN;legs.ToFWithAttachedWait_min(legs.Direction=="Outbound")],[],'omitnan');
            cases.KikiMaxReturnToFWithAttachedWait_min(j) = ...
                max([NaN;legs.ToFWithAttachedWait_min(legs.Direction=="Return")],[],'omitnan');
            cases.KikiMaxInFlightHoldPerLeg_min(j) = max(legs.InFlightHold_min);
            cases.KikiMaxEclipseHoldPerLeg_min(j) = max(legs.EclipseHold_min);
            cases.KikiMaxSingleHold_min(j) = max(legs.LongestInFlightHold_min);
            cases.KikiMaxAttachedWaitBeforeLeg_min(j) = max(legs.AttachedWaitBeforeLeg_min);
            cases.KikiMaxAttachedEclipseWaitBeforeLeg_min(j) = max(legs.AttachedEclipseWaitBeforeLeg_min);
            fprintf(['Maxima [min]: outbound %.2f, return %.2f, in-flight hold per leg %.2f, ' ...
                'shadow during in-flight holds per leg %.2f, single hold %.2f, ' ...
                'attached wait %.2f, attached wait in shadow %.2f.\n'], ...
                cases.KikiMaxOutboundToF_min(j),cases.KikiMaxReturnToF_min(j), ...
                cases.KikiMaxInFlightHoldPerLeg_min(j),cases.KikiMaxEclipseHoldPerLeg_min(j), ...
                cases.KikiMaxSingleHold_min(j),cases.KikiMaxAttachedWaitBeforeLeg_min(j), ...
                cases.KikiMaxAttachedEclipseWaitBeforeLeg_min(j));
        end
        cases.RunStatus(j) = "Completed";
        if ~isempty(study.openItems)
            cases.RunStatus(j) = "Blocked";
            cases.FirstIssue(j) = study.openItems.Vehicle(1)+": "+study.openItems.Reason(1);
        end
        if isscalar(study.figures) && isgraphics(study.figures,'figure')
            tab = findobj(study.figureTabs,'Tag','Environment_Assembly_Duty_Cycle_1');
            if isscalar(tab), tab.Parent.SelectedTab = tab; end
        end
        studies{j} = study;
    catch err
        cases.RunStatus(j) = "Error";
        cases.FirstIssue(j) = string(err.message);
        warning('FABER:EclipseCase','%s: %s',label,err.message);
    end
    writetable(cases,summaryFile);
end
end

function legs = kikiLegTiming(events,visits)
legs = table('Size',[0 15], ...
    'VariableTypes',{'double','string','string','string','double','double','double','double', ...
        'double','double','double','double','double','double','double'}, ...
    'VariableNames',{'Visit','Vehicle','Leg','Direction','Departure_s','Arrival_s','ToF_min', ...
        'Moving_min','InFlightHold_min','EclipseHold_min','LongestInFlightHold_min', ...
        'AttachedWaitBeforeLeg_min','AttachedEclipseWaitBeforeLeg_min', ...
        'AttachedWaitBeforeHandover_min','ToFWithAttachedWait_min'});
arrivals = events(startsWith(events.Vehicle,"Kiki ") & endsWith(events.Activity," terminal arrival"),:);
arrivals = sortrows(arrivals,'End_s');
for j = 1:height(arrivals)
    a = arrivals(j,:);
    label = extractBefore(a.Activity," terminal arrival");
    e = events(events.Vehicle==a.Vehicle,:);
    depart = e.Start_s(e.Activity==label+" departure" & e.Start_s<=a.Start_s);
    if isempty(depart), continue; end
    depart = max(depart);
    waiting = startsWith(e.Activity,"Eclipse wait before "+label) & ...
        e.Start_s>=depart & e.End_s<=a.End_s;
    holdTimes = (e.End_s(waiting)-e.Start_s(waiting))/60;
    tof = (a.End_s-depart)/60;

    % Attached waits can be split into a reserved delay and a sunlight wait.
    attached = e(startsWith(e.Activity,"Attached wait before "+label) & e.Start_s<e.End_s,:);
    waitStart = depart;
    attachedEclipse_min = 0;
    previous = find(abs(attached.End_s-waitStart)<1e-6,1);
    while ~isempty(previous)
        attachedEclipse_min = attachedEclipse_min+attached.Eclipse_min(previous);
        waitStart = attached.Start_s(previous);
        previous = find(abs(attached.End_s-waitStart)<1e-6,1);
    end
    pair = str2double(extractAfter(a.Vehicle,"Kiki "));
    prior = visits(visits.Pair==pair & visits.LoadStart_s<=depart,:);
    visit = NaN;
    if ~isempty(prior)
        [~,index] = max(prior.LoadStart_s);
        visit = prior.Queue(index);
    end
    direction = "Outbound";
    if endsWith(label," unloaded"), direction = "Return"; end
    beforeLeg_min = (depart-waitStart)/60;
    beforeHandover_min = 0;
    if endsWith(label," loaded")
        % Attribute the host wait to the delivery that brought the box.
        % Bound the search to this visit because later deliveries reuse labels.
        nextDeparture = min([Inf;e.Start_s(endsWith(e.Activity," departure") & e.Start_s>=a.End_s)]);
        handover = extractBefore(label,strlength(label)-strlength(" loaded")+1)+" handover to Rango";
        hostWait = e.Activity=="Attached wait before "+handover & ...
            e.Start_s>=a.End_s & e.End_s<=nextDeparture;
        beforeHandover_min = sum(e.End_s(hostWait)-e.Start_s(hostWait))/60;
    end
    legs(end+1,:) = {visit,a.Vehicle,label,direction,depart,a.End_s,tof,tof-sum(holdTimes), ...
        sum(holdTimes),sum(e.Eclipse_min(waiting)),max([0;holdTimes]),beforeLeg_min, ...
        attachedEclipse_min,beforeHandover_min,tof+beforeLeg_min+beforeHandover_min};
end
end

function selected = rankWindows(folder,cluster,epochs,horizon_days)
reference = fullfile(folder,"FABER_"+cluster+"_Eclipse_2038.txt");
date = '(\d{2} [A-Za-z]{3} \d{4} \d{2}:\d{2}:\d{2}\.\d+)';
pattern = ['(?m)^\s*' date '\s+' date '\s+[\d.]+\s+Earth\s+(Umbra|Penumbra|Antumbra)'];
tokens = regexp(fileread(reference),pattern,'tokens');
assert(~isempty(tokens),'No shadow intervals found in %s.',reference);
rows = vertcat(tokens{:});
start = datetime(rows(:,1),'InputFormat','dd MMM yyyy HH:mm:ss.SSS','Locale','en_US','TimeZone','UTC');
finish = datetime(rows(:,2),'InputFormat','dd MMM yyyy HH:mm:ss.SSS','Locale','en_US','TimeZone','UTC');
umbra = strcmp(rows(:,3),'Umbra');
count = zeros(size(epochs));
hasShadow = false(size(epochs));
shortest = nan(size(epochs));
longest = nan(size(epochs));
for i = 1:numel(epochs)
    stop = epochs(i)+days(horizon_days);
    overlap = start<stop & finish>epochs(i);
    hasShadow(i) = any(overlap);
    active = overlap & umbra;
    duration = minutes(finish(active)-start(active));
    count(i) = numel(duration);
    if count(i)>0
        shortest(i) = min(duration);
        longest(i) = max(duration);
    end
end
positive = count>0;
assert(any(positive),'No eclipse-bearing %s windows found.',cluster);
labels = ["max-max";"max-min";"min-min";"min-max"];
indices = zeros(4,1);
high = find(count==max(count));
low = find(count==min(count(positive)));
[~,a] = max(longest(high));
[~,b] = min(shortest(high));
[~,c] = min(shortest(low));
[~,d] = max(longest(low));
indices(:) = [high(a);high(b);low(c);low(d)];

data = readmatrix(fullfile(folder,"FABER_"+cluster+"_SunOrbit_2038.txt"), ...
    'FileType','text','Delimiter','S');
data = data(all(isfinite(data),2),:);
[t,ordered] = unique(data(:,1));
state = interp1(t,data(ordered,2:10),days(epochs-epochs(1)),'linear');
r = state(:,1:3);
v = state(:,4:6);
sun = state(:,7:9);
normal = cross(r,v,2);
normal = normal./vecnorm(normal,2,2);
sun = sun./vecnorm(sun,2,2);
beta = asind(max(-1,min(1,sum(normal.*sun,2))));
if cluster=="SSO"
    shadowFree = find(~hasShadow);
    assert(~isempty(shadowFree),'No SSO window is free of reference umbra and penumbra.');
    [~,best] = max(abs(beta(shadowFree)));
    labels(end+1) = "no-eclipse";
    indices(end+1) = shadowFree(best);
end
normal = normal(indices,:);
r = r(indices,:);
raan = mod(atan2d(normal(:,1),-normal(:,2)),360);
inclination = acosd(normal(:,3));
node = [cosd(raan),sind(raan),zeros(size(raan))];
transverse = cross(normal,node,2);
argumentLatitude = mod(atan2d(sum(r.*transverse,2),sum(r.*node,2)),360);
% Keep the Phase A cluster altitude and initialize the plane and phase from GMAT.
altitude = repmat(457.25,size(raan));
if cluster=="SSO", altitude(:) = 680.12; end
selected = table(repmat(cluster,size(raan)),labels,epochs(indices),count(indices), ...
    shortest(indices),longest(indices),beta(indices),altitude,inclination,raan,argumentLatitude, ...
    'VariableNames',{'Cluster','Case','EpochUTC','ReferenceUmbraCount','ReferenceMinUmbra_min', ...
    'ReferenceMaxUmbra_min','ReferenceBeta_deg','ReferenceAltitude_km','ReferenceInclination_deg', ...
    'ReferenceRAAN_deg','ReferenceArgumentOfLatitude_deg'});
end
