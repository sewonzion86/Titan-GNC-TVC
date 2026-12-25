function res = Titan_Verify_MC(N,doPlots)
% Check Titan_GNC_TVC against nine requirements: ten stress cases, then N random landings.
%
%   Titan_Verify_MC(0);          stress cases only
%   res = Titan_Verify_MC(200);  stress cases, 200 random landings and the plots
%
% Runs in MATLAB and in GNU Octave.

if nargin < 1, N = 200; end
if nargin < 2, doPlots = N > 0; end
d = pi/180;

REQ = {
 'R1 touchdown vz between -2 and 0 m/s'   @(o) o.touchVz > -2.0 && o.touchVz < 0
 'R2 lateral speed < 1 m/s'               @(o) o.touchLatSpeed < 1.0
 'R3 tilt < 10 deg'                       @(o) o.touchTiltDeg < 10
 'R4 landing error < 5 m'                 @(o) o.landErr < 5.0
 'R5 propellant left >= 10 kg'            @(o) o.propLeft >= 10
 'R6 peak gimbal < 10.8 deg (90 %)'       @(o) o.maxGimbalDeg < 10.8
 'R7 run ends with a touchdown'           @(o) strcmp(o.status,'TOUCHDOWN')
 'R8 ignition above 100 m'                @(o) o.ignitionAlt > 100
 'R9 final position estimate < 5 m off'   @(o) o.navErrEnd < 5.0
};

CASES = {
 'nominal'                        struct()
 'engine out (engine 2, at 100 m)' struct('engFailIdx',2)
 'dense air +10%'                 struct('rhoScale',1.10)
 'thin air -10%'                  struct('rhoScale',0.90)
 'wind x3'                        struct('windScale',3)
 'Isp -3%'                        struct('IspScale',0.97)
 'mass +3%'                       struct('massScale',1.03)
 'TVC misalign x3'                struct('misalign',3*[0.2;-0.15]*d)
 'gyro bias x3'                   struct('gyroBias',3*[0.010;-0.008;0.006]*d)
 'start 180 m off target'         struct('x0',[-150;100])
};

fprintf('=== STRESS CASES ===\n');
res.cases = false(size(CASES,1),1);
for i = 1:size(CASES,1)
    o = quietRun(7,CASES{i,2});
    res.cases(i) = all(cellfun(@(f) f(o),REQ(:,2)));
    word = {'FAIL','PASS'};
    fprintf('%-34s %s  vz %.2f  lat %.2f  err %.2f m  gimbal %.1f deg  prop left %.1f kg\n',CASES{i,1}, ...
            word{1+res.cases(i)},o.touchVz,o.touchLatSpeed,o.landErr,o.maxGimbalDeg,o.propLeft);
end
if N < 1, return; end

fprintf('\n=== MONTE CARLO (N = %d) ===\n',N);
if exist('OCTAVE_VERSION','builtin') ~= 0, rand('twister',2026); randn('twister',2026); else, rng(2026); end
U = rand(N,5);  G = randn(N,15);            % draw everything first: each run resets the random stream
span = @(k,j,a,b) a + (b-a)*U(k,j);
pass = false(N,size(REQ,1));  M = zeros(N,6);
for k = 1:N
    g = G(k,:)';
    op = struct('windScale',span(k,1,0.5,3.0),'rhoScale',span(k,2,0.90,1.10),'massScale',span(k,3,0.97,1.03), ...
                'IspScale',span(k,4,0.97,1.03),'TmaxScale',span(k,5,0.90,1.00), ...
                'x0',[-60;30] + 40*g(1:2),'v0',[0.8;0.1;-7] + 0.5*g(3:5),'tilt0',abs(3*d + 1.5*d*g(6)), ...
                'misalign',[0.2;-0.15]*d + 0.1*d*g(7:8),'gyroBias',[0.010;-0.008;0.006]*d.*(1 + 0.5*g(9:11)), ...
                'accBias',[0.004;-0.003;0.005] + 0.002*g(12:14));
    o = quietRun(1000+k,op);
    pass(k,:) = cellfun(@(f) f(o),REQ(:,2))';
    M(k,:) = [o.touchVz o.touchLatSpeed o.touchTiltDeg o.landErr o.propLeft o.maxGimbalDeg];
end
ok = all(pass,2);
fprintf('All nine requirements met: %d of %d runs\n\n',sum(ok),N);
for r = 1:size(REQ,1), fprintf('  %-42s %5.1f %%\n',REQ{r,1},100*mean(pass(:,r))); end
names = {'vertical speed (m/s)','lateral speed (m/s)','tilt (deg)','landing error (m)','propellant left (kg)','peak gimbal (deg)'};
fprintf('\n%-22s %9s %9s %9s %9s\n','','mean','std','min','max');
for j = 1:6, fprintf('%-22s %9.3f %9.3f %9.3f %9.3f\n',names{j},mean(M(:,j)),std(M(:,j)),min(M(:,j)),max(M(:,j))); end
res.pass = pass;  res.metrics = M;  res.names = names;

if doPlots
    limit = [-2 1 10 5 10 10.8];
    figure('Name','Monte Carlo');
    for j = 1:6
        subplot(2,3,j); hist(M(:,j),20); hold on; grid on;
        plot(limit(j)*[1 1],ylim,'r','LineWidth',1.5); title(names{j});
    end
end
end

function o = quietRun(seed,op)
o = [];
evalc('o = Titan_GNC_TVC(false,seed,op);');      % evalc hides the text report
end
