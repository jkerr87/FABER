function result = FABER_orbit_change_lambert(mu,Re,cfg)
% FABER_ORBIT_CHANGE_LAMBERT
%
% Minimum-Delta-V two-impulse transfer between circular orbits.
%
% Requirements:
%   - Prescribed change in altitude
%   - Prescribed change in inclination
%   - Free final argument of latitude
%   - Fixed RAAN by default
%
% Uses existing:
%   FABER_lambert_handoff.m
%   FABER_relative_state.m
%   lambertMR.m
%
% UNITS
%   mu                 [km^3/s^2]
%   Re                 [km]
%   altitude           [km]
%   inclination        [deg]
%   time               [s]
%   output Delta V     [m/s]
%
% The departure state is ATLANTE's nominal circular orbit,
% not the TAXI parking offset.
%
% The calculation is TWO-BODY and does not include J2 during
% the transfer.
%
% ------------------------------------------------------------

%% USER INPUTS

h0 = cfg.h_target_km;
i0 = cfg.i_target_deg;

deltaH = cfg.hClientSpread_km;
deltaI = cfg.iClientSpread_deg;

hFinal = h0 + deltaH*2;
iFinal = i0 + deltaI*2;

RAAN = cfg.outboundAtlanteRAAN_deg;
uDeparture = cfg.outboundDepartureArgumentOfLatitude_deg;

% Screening settings
minPerigee_km = cfg.outboundMinimumPerigee_km;

% Default transfer-duration range
if isfield(cfg,'orbitChangeTOF_min_s')
    Tmin = cfg.orbitChangeTOF_min_s;
else
    Tmin = 600;
end

if isfield(cfg,'orbitChangeTOF_max_s')
    Tmax = cfg.orbitChangeTOF_max_s;
else
    Tmax = 3*3600;
end

if isfield(cfg,'orbitChangeMaxRevolutions')
    maxRev = cfg.orbitChangeMaxRevolutions;
else
    maxRev = 1;
end

assert(Tmax > Tmin,'Maximum TOF must exceed minimum TOF.');
assert(hFinal > 0,'Final altitude must be positive.');
assert(iFinal >= 0 && iFinal <= 180, ...
    'Final inclination must be between 0 and 180 degrees.');

%% INITIAL ORBIT

r0 = Re + h0;
rf = Re + hFinal;

departure = 1000*circularState( ...
    mu,r0,i0,RAAN,uDeparture);

% Departure is expressed in metres and m/s.

%% OPTIMIZATION GRIDS

% First search: coarse angular grid
coarseAngles = 0:15:345;

% Transfer-time grid
TOF = linspace(Tmin,Tmax,30);

% Zero relative offset at the target
gateLVLH = zeros(6,1);

bestDV = inf;
bestTransfer = [];
bestAngle = NaN;
bestRev = NaN;

records = [];

%% COARSE SEARCH

for rev = 0:maxRev

    for angle = coarseAngles

        % Circular target state at freely chosen orbital position
        target = 1000*circularState( ...
            mu,rf,iFinal,RAAN,angle);

        % Fixed candidate state; not a moving rendezvous target
        chiefAtTime = @(dt) target;

        transfer = FABER_lambert_handoff( ...
            mu,Re,departure,chiefAtTime, ...
            gateLVLH,0, ...
            2*pi*sqrt(rf^3/mu), ...
            rev,TOF,minPerigee_km);

        if isempty(transfer)
            continue
        end

        dv1 = norm(transfer.departureBurn_mps);
        dv2 = norm(transfer.arrivalBurn_mps);

        dvTotal = dv1 + dv2;

        records(end+1,:) = [ ...
            angle, ...
            rev, ...
            transfer.transferTime_s, ...
            dv1, ...
            dv2, ...
            dvTotal]; %#ok<AGROW>

        if dvTotal < bestDV

            bestDV = dvTotal;
            bestTransfer = transfer;
            bestAngle = angle;
            bestRev = rev;

        end
    end
end

if isempty(bestTransfer)
    error('No feasible Lambert transfer found.');
end

%% FINE SEARCH

% Refine the final orbital position around the coarse optimum
fineAngles = bestAngle + (-15:1:15);

% Refine transfer time near the best coarse solution
Tbest = bestTransfer.transferTime_s;

fineTOF = linspace( ...
    max(Tmin,Tbest-600), ...
    min(Tmax,Tbest+600), ...
    41);

for rev = 0:maxRev

    for angle = fineAngles

        angleWrapped = mod(angle,360);

        target = 1000*circularState( ...
            mu,rf,iFinal,RAAN,angleWrapped);

        chiefAtTime = @(dt) target;

        transfer = FABER_lambert_handoff( ...
            mu,Re,departure,chiefAtTime, ...
            gateLVLH,0, ...
            2*pi*sqrt(rf^3/mu), ...
            rev,fineTOF,minPerigee_km);

        if isempty(transfer)
            continue
        end

        dv1 = norm(transfer.departureBurn_mps);
        dv2 = norm(transfer.arrivalBurn_mps);
        dvTotal = dv1 + dv2;

        records(end+1,:) = [ ...
            angleWrapped,rev, ...
            transfer.transferTime_s, ...
            dv1,dv2,dvTotal]; %#ok<AGROW>

        if dvTotal < bestDV

            bestDV = dvTotal;
            bestTransfer = transfer;
            bestAngle = angleWrapped;
            bestRev = rev;

        end
    end
end

%% VERIFY FINAL ORBITAL ELEMENTS

xFinal = bestTransfer.arrivalPostBurnECI;

r = xFinal(1:3)/1000;
v = xFinal(4:6)/1000;

hVec = cross(r,v);
hMag = norm(hVec);

inclination = acosd( ...
    max(-1,min(1,hVec(3)/hMag)));

energy = dot(v,v)/2 - mu/norm(r);

a = -mu/(2*energy);

eVec = cross(v,hVec)/mu - r/norm(r);
eccentricity = norm(eVec);

altitude = a-Re;

%% OUTPUT

result = struct();

result.initialAltitude_km = h0;
result.finalAltitude_km = altitude;

result.initialInclination_deg = i0;
result.finalInclination_deg = inclination;

result.deltaAltitude_km = altitude-h0;
result.deltaInclination_deg = inclination-i0;

result.finalEccentricity = eccentricity;

result.deltaV_mps = bestDV;

result.departureDV_mps = ...
    norm(bestTransfer.departureBurn_mps);

result.arrivalDV_mps = ...
    norm(bestTransfer.arrivalBurn_mps);

result.transferTime_s = bestTransfer.transferTime_s;
result.transferTime_min = bestTransfer.transferTime_s/60;

result.arrivalArgument_deg = bestAngle;
result.revolutions = bestRev;

result.transfer = bestTransfer;

result.search = array2table(records, ...
    'VariableNames',{ ...
    'ArrivalArgument_deg', ...
    'Revolutions', ...
    'TOF_s', ...
    'DepartureDV_mps', ...
    'ArrivalDV_mps', ...
    'TotalDV_mps'});

%% DISPLAY

fprintf('\n====================================\n');
fprintf('FABER ORBIT CHANGE - LAMBERT\n');
fprintf('====================================\n');

fprintf('Initial altitude: %.3f km\n',h0);
fprintf('Final altitude:   %.3f km\n',altitude);

fprintf('Initial inclination: %.4f deg\n',i0);
fprintf('Final inclination:   %.4f deg\n',inclination);

fprintf('Final eccentricity: %.8f\n',eccentricity);

fprintf('\nOptimal arrival argument: %.2f deg\n',bestAngle);
fprintf('Lambert revolutions: %d\n',bestRev);

fprintf('\nDeparture DV: %.4f m/s\n', ...
    result.departureDV_mps);

fprintf('Arrival DV: %.4f m/s\n', ...
    result.arrivalDV_mps);

fprintf('TOTAL DV: %.4f m/s\n',bestDV);

fprintf('Transfer TOF: %.2f min\n', ...
    result.transferTime_min);

fprintf('====================================\n');

end

%% LOCAL FUNCTION

function x = circularState(mu,r,inc,raan,u)

radial = [ ...
    cosd(raan);
    sind(raan);
    0];

transverse = [ ...
    -sind(raan)*cosd(inc);
     cosd(raan)*cosd(inc);
     sind(inc)];

position = r*( ...
    cosd(u)*radial + sind(u)*transverse);

velocity = sqrt(mu/r)*( ...
    -sind(u)*radial + cosd(u)*transverse);

x = [position;velocity];

end