clear all; close all;
% Three-state dynamic regulatory-response model, m=4 and tau=5 years.
% Run from the Code folder: run_all
% Outputs are written to Results:
%   figures/    the paper's figures (PDF and PNG)
%   tables/     the paper's tables (CSV and Markdown)
%   numerical/  full-precision numerical results (CSV, MAT)
cfg.seed=0;
cfg.hillExponent=4;
cfg.responseTime=5;
cfg.maxRegulationRate=100;
cfg.starts=[40 40 40 40 25 25];
cfg.searchStep=1;
cfg.polishStep=.25;
cfg.polishCandidates=5;
cfg.polishRestarts=2;
cfg.finalRelTol=1e-8;
cfg.visible='off';
cfg.useCache=false; % Refit first; no reuse of old Hill-model caches.
codeDir=fileparts(mfilename('fullpath'));
paperDir=fileparts(codeDir);
dataDir=fullfile(paperDir,'Data');
resultsDir=fullfile(paperDir,'Results');
out=fullfile(resultsDir,'numerical');
for folder={out,fullfile(resultsDir,'figures'),fullfile(resultsDir,'tables')}
    if ~isfolder(folder{1}),mkdir(folder{1});end
end
started=tic;
cases=loadCases(dataDir);
checkSolver(cases,cfg);
fits=cell(1,6);
for k=1:6
    fprintf('Fitting exponential-response history: %s (%d starts)\n', ...
            cases(k).name,cfg.starts(k));
    fits{k}=fitCase(cases(k),cfg,k);
    q=fits{k}.q;
    fprintf('  alpha %.6g, K %.6g, m %.0f, v0 %.6g, r0 %.6g, beta %.6g, rms %.5f\n', ...
         q(1),q(2),q(4),q(5),q(6),fits{k}.beta,fits{k}.rms);
end
save(fullfile(out,'fits_dynamic_m4_tau5.mat'),'fits','cases','cfg');
results=makeFigures(cases,fits,dataDir,out,cfg);
results.volvoAmazon=makeVolvoAmazon(dataDir,out,cfg);
results.ai=makeAI(cases,fits,dataDir,out,cfg);
results.sensitivity=makeResponseTimeSensitivity(cases,fits,results.ai,out,cfg);
results.roadUse=makeRoadUseData(paperDir,out);
makeTables(cases,fits,results,dataDir,out,codeDir);
save(fullfile(out,'results_dynamic_m4_tau5.mat'),'results','fits','cases','cfg');
fprintf('Completed in %.1f seconds. Outputs: %s\n',toc(started),out);
fprintf('Running uncertainty and sensitivity analysis...\n');
run(fullfile(codeDir,'uncertainty_sensitivity.m'));

function result=makeVolvoAmazon(dataDir,out,cfg)
A=load(fullfile(dataDir,'volvo_amazon.txt'));
c.name='Volvo Amazon'; c.year=A(:,1); c.v=A(:,2);
c.population=ones(size(c.year)); peak=max(c.v);
c.lo=[.005 .6*peak .001*peak 1e-6];
c.hi=[.8 100*peak 5*peak 100];
c.initial=[.08 2*peak c.v(1) .1];
cfg.starts(7)=40;
f=fitCase(c,cfg,7);
t=linspace(c.year(1),c.year(end),500)';
[logv,~,~]=solveAccurate(c,f.q,t,f.q(6),0,cfg.finalRelTol);
h=newFigure([850 560],cfg);
plot(t,exp(logv),'k-','LineWidth',1.5); hold on;
plot(c.year,c.v,'ko','MarkerFaceColor','w');
xlabel('Model year'); ylabel('Production (thousand vehicles/model year)');
legend('Model','Observations','Location','northwest'); tidy(c.year);
exportFigure(h,'FigS1_volvo_amazon',out);
result.caseData=c; result.fit=f;
end

function S=makeResponseTimeSensitivity(C,F,A,out,cfg)
% Refit all histories at each response time before transferring beta to AI.
times=[2 5 10]; rows={}; rowsAI={};
for j=1:numel(times)
 tau=times(j);cf=cfg;cf.responseTime=tau;
 for k=1:6
  if tau==5,f=F{k};else,f=fitCase(C(k),cf,k);end
  q=f.q; rows(end+1,:)={tau,C(k).name,q(1),q(2),q(5),q(6),f.beta,f.rms}; %#ok<AGROW>
  t=(2025:.1:2040)'; [v,~,r]=simulateAI(t,A.Kv25,A.alpha,f.beta,4,A.I25,A.D25,log(1.036),tau);
  [peak,ix]=max(v); assert(r(1)==0);
  rowsAI(end+1,:)={tau,C(k).name,f.beta,t(ix),peak,v(51),v(end)}; %#ok<AGROW>
 end
end
S.historical=cell2table(rows,'VariableNames',{'tau_years','case_name','alpha','K','v0','r0','beta','logRMS'});
S.ai=cell2table(rowsAI,'VariableNames',{'tau_years','case_name','beta','peak_year','peak','incidents2030','incidents2040'});
writetable(S.historical,fullfile(out,'response_time_historical.csv'));
writetable(S.ai,fullfile(out,'response_time_ai_3p6.csv'));
end

function C=loadCases(D)
names={'Lead in gasoline','Asbestos','Tobacco','Chlorofluorocarbons', ...
       'Road deaths, Scandinavia','Road deaths, United States'};
files={'lead_gasoline_us','asbestos_consumption_us','cigarettes_canada', ...
       'cfc_production_world','road_deaths_scandinavia','road_deaths_us'};
units={'kt Pb/yr','kt/yr','cigarettes/adult/day','kt/yr','deaths/yr','deaths/yr'};
regions={'United States','United States','Canada','world','NO, DK, SE','United States'};
for k=1:6
    A=load(fullfile(D,[files{k} '.txt']));
    if k==4
        A=A(A(:,1)>=1950,:);  % CFC: established-growth window, 1950--2000.
    end
    col=2; if k==5,col=5;end
    c.name=names{k};c.file=files{k};c.unit=units{k};
    c.region=regions{k};
    c.year=A(:,1);c.v=A(:,col);c.road=k>=5;
    c.population=ones(size(c.year)); % No population threshold in new model.
    assert(all(diff(c.year)==1) && all(c.v>0) && all(isfinite(c.v)), ...
        'Observed series must be consecutive and positive.');
    peak=max(c.v);
    % Four fitted parameters: alpha, K, v0, r0. Wide positive r0 bound.
    c.lo=[.005 .6*peak .001*peak 1e-6];
    c.hi=[.8 100*peak 5*peak 100];
    c.initial=[.08 2*peak c.v(1) .1];
    C(k)=c; %#ok<AGROW>
end
end

function f=fitCase(c,cfg,index)
% q = [alpha,K,K/alpha,m,v0,r0]. Third slot is an UNUSED compatibility
% placeholder: the response contains no independently fitted threshold.
g1=makeGrid(c,cfg.searchStep);g2=makeGrid(c,cfg.polishStep);
lo=c.lo; hi=c.hi;lo(2:4)=log(lo(2:4));hi(2:4)=log(hi(2:4));
decode=@(z) fromZ(z,lo,hi,cfg.hillExponent,cfg.responseTime);
search=@(z) loss(decode(z),c,g1);
polish=@(z) loss(decode(z),c,g2);
rng(cfg.seed+index,'twister');n=cfg.starts(index);
U=.002+.996*rand(n,4);Z=log(U./(1-U));
Z(1,:)=toZ(c.initial,lo,hi);
for i=2:min(n,10)
    q=c.initial;
    capacities=[.8 1 1.5 3 10 30 60 90 10];
    strengths=[.001 .01 .05 .2 .5 1 5 20 80];
    q(2)=max(c.lo(2)*1.001,min(c.hi(2)*.999,max(c.v)*capacities(i-1)));
    q(4)=strengths(i-1);
    Z(i,:)=toZ(q,lo,hi);
end
F=inf(n,1);
opt=optimset('Display','off','MaxFunEvals',3500,'MaxIter',3500, ...
             'TolX',1e-4,'TolFun',1e-7);
for j=1:n
    [Z(j,:),F(j)]=fminsearch(search,Z(j,:),opt);
    if mod(j,10)==0
        fprintf('  %d/%d starts; best log-rms %.5f\n',j,n,sqrt(min(F)/numel(c.v)));
    end
end
[~,order]=sort(F);best=inf;
opt=optimset(opt,'MaxFunEvals',12000,'MaxIter',12000,'TolX',1e-8,'TolFun',1e-10);
for j=order(1:min(cfg.polishCandidates,n))'
    z=Z(j,:);
    for rr=1:cfg.polishRestarts
        [z,value]=fminsearch(polish,z,opt);
    end
    if value<best,best=value;bestz=z;end
end
f.q=decode(bestz);
[logv,~,~]=solveAccurate(c,f.q,c.year,f.q(6),0,cfg.finalRelTol);
f.F=sum((logv-log(c.v)).^2);f.rms=sqrt(f.F/numel(c.v));
lowLog=solveRK(f.q,g2,f.q(6),0);
f.maxLogError=max(abs(logv-lowLog));
f.accuratePolish=f.maxLogError>1e-3;
if f.accuratePolish
    accurate=@(z) accurateLoss(decode(z),c,cfg.finalRelTol);
    [bestz,~]=fminsearch(accurate,bestz,opt);
    f.q=decode(bestz);
    [logv,~,~]=solveAccurate(c,f.q,c.year,f.q(6),0,cfg.finalRelTol);
    f.F=sum((logv-log(c.v)).^2);f.rms=sqrt(f.F/numel(c.v));
end
[tighter,~,~]=solveAccurate(c,f.q,c.year,f.q(6),0,cfg.finalRelTol/10);
f.finalConvergence=max(abs(logv-tighter));
assert(f.finalConvergence<1e-4,'ODE convergence check failed');
qq=[f.q(1) f.q(2) f.q(5) f.q(6)];qq(2:4)=log(qq(2:4));
frac=(qq-lo)./(hi-lo);f.atBound=frac<1e-4 | frac>1-1e-4;
f.beta=f.q(6)/f.q(1); f.p0=f.q(5)/f.q(2);
end

function z=toZ(q,lo,hi)
q=q([1 2 3 4]);q(2:4)=log(q(2:4));
u=min(max((q-lo)./(hi-lo),1e-8),1-1e-8);
z=log(u./(1-u));
end

function q=fromZ(z,lo,hi,mFixed,tau)
u=1./(1+exp(-max(min(z,40),-40)));
w=lo+(hi-lo).*u;w(2:4)=exp(w(2:4));
q=[w(1) w(2) w(2)/w(1) mFixed w(3) w(4) tau];
end

function g=makeGrid(c,h)
assert(abs(1/h-round(1/h))<1e-12,'RK4 step must divide 1 year');
g.h=h;g.n=round((c.year(end)-c.year(1))/h);
stageYears=c.year(1)+(0:2*g.n)'*(h/2);
g.P=interp1(c.year,c.population,stageYears,'linear');
g.take=1:round(1/h):g.n+1;
end
function F=loss(q,c,g)
y=solveRK(q,g,q(6),0);
F=sum((y-log(c.v)).^2);
if ~isfinite(F),F=1e30;end
end
function F=accurateLoss(q,c,tol)
y=solveAccurate(c,q,c.year,q(6),0,tol);
F=sum((y-log(c.v)).^2);
if ~isfinite(F),F=1e30;end
end
function logv=solveRK(q,g,r0,Dinit)
h=g.h; y=[0;Dinit/q(5);0]; z=zeros(g.n+1,1);
for i=1:g.n
    A=historicalVectorRHS(0,y,[],q,r0);
    B=historicalVectorRHS(0,y+h*A/2,[],q,r0);
    C=historicalVectorRHS(0,y+h*B/2,[],q,r0);
    D=historicalVectorRHS(0,y+h*C,[],q,r0);
    y=y+h*(A+2*B+2*C+D)/6; z(i+1)=y(1);
end
logv=log(q(5))+z(g.take);
end

function [logv,damage,rate]=solveAccurate(c,q,t,r0,Dinit,tol,rinit) %#ok<INUSD>
if nargin<7,rinit=0;end
t=t(:);assert(all(diff(t)>0));
opts=odeset('RelTol',tol,'AbsTol',tol*1e-3,'MaxStep',.5);
sol=ode45(@(s,y) historicalVectorRHS(s,y,[],q,r0), ...
          [t(1) t(end)],[0;Dinit/q(5);rinit],opts);
Y=deval(sol,t)';
logv=log(q(5))+Y(:,1);damage=q(5)*Y(:,2);rate=Y(:,3);
assert(all(isfinite(logv)) && all(diff(damage)>=-1e-5));
assert(all(rate>=-1e-8) && all(rate<=max(r0,rinit)+1e-8));
end

function dy=historicalVectorRHS(t,y,P,q,r0) %#ok<INUSD>
u=y(1);D=y(2);r=y(3);v=q(5)*exp(max(min(u,300),-500));
z=(q(1)*q(5)*max(D,0)/q(2))^q(4);
target=r0*(-expm1(-z));
if isinf(q(2)),natural=q(1);else,natural=q(1)*(1-v/q(2));end
tau=5;if numel(q)>=7,tau=q(7);end
dy=[natural-r;exp(max(min(u,300),-500));(target-r)/tau];
end

function checkSolver(C,cfg)
c=C(1);q=[.08 50 50/.08 4 10 0];
g=makeGrid(c,cfg.polishStep);
qa=q;qa(2)=Inf;
logv=solveRK(qa,g,0,0);
assert(max(abs(logv-(log(q(5))+q(1)*(c.year-c.year(1)))))<1e-8);
[lv,D,r]=solveAccurate(c,q,c.year,0,0,cfg.finalRelTol);
t=c.year-c.year(1);
vExact=q(2)./(1+(q(2)/q(5)-1).*exp(-q(1)*t));
DExact=q(2)/q(1).*log1p(q(5)/q(2).*expm1(q(1)*t));
assert(max(abs(exp(lv)-vExact)./max(1,vExact))<1e-5);
assert(max(abs(D-DExact)./max(1,DExact))<1e-5);
assert(all(r==0));
q(6)=.3;
[~,d,r]=solveAccurate(c,q,c.year,q(6),0,cfg.finalRelTol);
assert(all(diff(r)>=-1e-12) && all(r>=0) && all(r<=q(6)+1e-12));
assert(all(r<=q(6)*(-expm1(-(q(1)*d/q(2)).^q(4)))+1e-8));
fprintf('Solver checks passed (logistic exact, cumulative state, bounded exponential response).\n');
end

function R=makeFigures(C,F,D,out,cfg) %#ok<INUSD>
% Six fitted histories, advance/delay by 2/5 yr, strengthen/weaken
% by 25/50%, and exchange recorded R(t) between road regions.
previous=get(groot,{'defaultAxesFontName','defaultAxesFontSize', ...
 'defaultTextFontName','defaultTextFontSize','defaultTextInterpreter', ...
 'defaultAxesTickLabelInterpreter','defaultLegendInterpreter'});
restore=onCleanup(@()set(groot,{'defaultAxesFontName','defaultAxesFontSize', ...
 'defaultTextFontName','defaultTextFontSize','defaultTextInterpreter', ...
 'defaultAxesTickLabelInterpreter','defaultLegendInterpreter'},previous)); %#ok<NASGU>
set(groot,'defaultAxesFontName','Calibri','defaultAxesFontSize',12, ...
 'defaultTextFontName','Calibri','defaultTextFontSize',12,'defaultTextInterpreter','tex', ...
 'defaultAxesTickLabelInterpreter','tex','defaultLegendInterpreter','tex');
titles={'Lead','Asbestos','Tobacco','CFCs', ...
 'Road deaths, Scandinavia','Road deaths, United States'};
% Red: earlier or stronger; blue: later or weaker. Black: fitted.
redDark=[.70 .12 .13];redLight=[.93 .47 .42];
blueDark=[.08 .32 .75];blueLight=[.45 .70 .92];
shifts=[5 2 0 -2 -5];strengths=[1.5 1.25 1 .75 .5];
colors=[redDark;redLight;0 0 0;blueLight;blueDark];
R.shiftYears=shifts;R.strengthFactors=strengths;
for k=1:6
    years=linspace(C(k).year(1),C(k).year(end),4*(numel(C(k).year)-1)+1)';
    ext=(C(k).year(1):.25:C(k).year(end)+5)';
    [le,de,re]=solveAccurate(C(k),F{k}.q,ext,F{k}.q(6),0,cfg.finalRelTol);
    [lv,d,r]=solveAccurate(C(k),F{k}.q,years,F{k}.q(6),0,cfg.finalRelTol);
    R.curves{k}=table(years,exp(lv),d,r, ...
        'VariableNames',{'year','v','damage','regulation'});
    R.extended{k}=table(ext,exp(le),de,re, ...
        'VariableNames',{'year','v','damage','regulation'});
    writetable(R.curves{k},fullfile(out,[C(k).file '_curve.csv']));
    for i=1:numel(shifts)
        [vv,~]=solveForced(years,F{k}.q,F{k}.q(5),ext,re,shifts(i),1);
        R.timing{k,i}=vv;
    end
    for i=1:numel(strengths)
        [vv,~]=solveForced(years,F{k}.q,F{k}.q(5),ext,re,0,strengths(i));
        R.strength{k,i}=vv;
    end
    % Own unperturbed forced solution must reproduce the original fit.
    assert(max(abs(R.timing{k,3}-exp(lv)))/max(exp(lv))<5e-3, ...
           'Prescribed R(t) does not reproduce fitted trajectory.');
    assert(max(abs(R.strength{k,3}-exp(lv)))/max(exp(lv))<5e-3);
    T=table(years,R.timing{k,1},R.timing{k,2},R.timing{k,3}, ...
      R.timing{k,4},R.timing{k,5}, ...
      'VariableNames',{'year','earlier5','earlier2','reference','later2','later5'});
    writetable(T,fullfile(out,[C(k).file '_timing.csv']));
    T=table(years,R.strength{k,1},R.strength{k,2}, ...
      R.strength{k,3},R.strength{k,4},R.strength{k,5}, ...
      'VariableNames',{'year','stronger50','stronger25','reference', ...
                       'weaker25','weaker50'});
    writetable(T,fullfile(out,[C(k).file '_strength.csv']));
end
h=newFigure([900 1050],cfg);tiledlayout(3,2,'TileSpacing','compact','Padding','compact');
for k=1:6
    nexttile;hold on;
    plot(C(k).year,C(k).v,'ko','MarkerSize',3);
    plot(R.curves{k}.year,R.curves{k}.v,'k-','LineWidth',1.3);
    title(sprintf('%c) %s','a'+k-1,titles{k}),'FontWeight','normal');
    ylabel('v');xlabel('Year');tidy(C(k).year);
    markRegulationMilestones(gca,k,C(k).year);
end
exportFigure(h,'Fig1_overview',out);
for type=1:2
    h=newFigure([1250 1220],cfg);tiledlayout(3,2,'TileSpacing','compact','Padding','compact');
    for k=1:6
        nexttile;hold on;
        if type==1,V=R.timing(k,:);else,V=R.strength(k,:);end
        years=R.curves{k}.year;
        handles=gobjects(1,5);
        for j=1:5
            handles(j)=plot(years,V{j},'Color',colors(j,:), ...
                 'LineWidth',1.5,'LineStyle','-');
        end
        plot(C(k).year,C(k).v,'ko','MarkerSize',2.5);
        title(sprintf('%c) %s','a'+k-1,titles{k}),'FontWeight','normal');
        xlabel('Year');ylabel('v');tidy(C(k).year);
        if k==1
            if type==1,labels={'5 years earlier','2 years earlier', ...
                 'Parameterized','2 years later','5 years later'};
            else,labels={'50% stronger','25% stronger','Parameterized', ...
                 '25% weaker','50% weaker'};end
            legend(handles,labels,'Location','northoutside', ...
                'NumColumns',3,'Box','off','FontSize',12);
        end
    end
    if type==1,exportFigure(h,'Fig2_timing',out);
    else,exportFigure(h,'Fig3_strength',out);end
end
% Common calendar period, 1950--2023, with the original fitted R(t)
% (including US cumulative history from 1920) prescribed externally.
years=(1950:2023)';
for j=1:2
    k=j+4;donor=11-k;own=R.extended{k};other=R.extended{donor};
    q=F{k}.q;v1950=interp1(own.year,own.v,1950,'linear');
    [vOwn,~]=solveForced(years,q,v1950,own.year,own.regulation,0,1);
    [vOther,~]=solveForced(years,q,v1950,other.year,other.regulation,0,1);
    R.swap(j).year=years;R.swap(j).ownAnnual=vOwn;
    R.swap(j).otherAnnual=vOther;
    R.swap(j).recorded=sum(C(k).v(C(k).year>=1950 & C(k).year<=2023));
    R.swap(j).own=sum(vOwn);R.swap(j).other=sum(vOther);
    R.swap(j).difference=R.swap(j).other-R.swap(j).own;
    writetable(table(years,vOwn,vOther, ...
        'VariableNames',{'year','own_response','transferred_response'}), ...
        fullfile(out,[C(k).file '_response_swap.csv']));
end
% Coupled exchanges begin at the common fitted 1950 state.
for j=1:2
    k=j+4; donor=11-k; q=F{k}.q; own=R.extended{k};
    ind=find(abs(own.year-1950)<1e-8,1);
    v0=own.v(ind); d0=own.damage(ind); q(5)=v0;
    rates=[F{donor}.q(6),q(1)*F{donor}.beta];
    for method=1:2
        [lv,~,~]=solveAccurate(C(k),q,years,rates(method),d0,cfg.finalRelTol,own.regulation(ind));
        R.exchange(j).annual(:,method)=exp(lv);
    end
    R.exchange(j).annual(:,3)=R.swap(j).otherAnnual;
    R.exchange(j).baseline=R.swap(j).ownAnnual;
    R.exchange(j).totals=sum(R.exchange(j).annual,1);
    R.exchange(j).percent=100*(R.exchange(j).totals/sum(R.exchange(j).baseline)-1);
    assert(max(abs(R.exchange(j).baseline-own.v(ismember(own.year,years))))<0.5, ...
       'Prescribed baseline differs from coupled baseline');
    writetable(table(years,R.exchange(j).baseline,R.exchange(j).annual(:,1), ...
       R.exchange(j).annual(:,2),R.exchange(j).annual(:,3), ...
       'VariableNames',{'year','baseline','r0_exchange','beta_exchange','prescribed_exchange'}), ...
       fullfile(out,[C(k).file '_three_exchanges.csv']));
end
h=newFigure([1300 500],cfg);tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
for j=1:2
    k=j+4;nexttile;hold on;ix=C(k).year>=1950 & C(k).year<=2023;
    plot(C(k).year(ix),C(k).v(ix)/1000,'ko','MarkerSize',2.5);
    plot(years,R.exchange(j).baseline/1000,'k-','LineWidth',1.6);
    plot(years,R.exchange(j).annual(:,1)/1000,'-','Color',[.48 .28 .57],'LineWidth',1.6);
    if j==1,title('Scandinavia with US r_0','FontWeight','normal');
    else,title('US with Scandinavian r_0','FontWeight','normal');end
    legend('Observed','Own parameters','Exchanged r_0','Location','northoutside','Box','off','FontSize',12);
    xlabel('Year');ylabel('Thousands of deaths per year');tidy(years);
end
exportFigure(h,'Fig4_road_swap',out);
h=newFigure([1300 500],cfg);tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
for j=1:2
    nexttile;hold on;
    plot(years,R.exchange(j).baseline/1000,'k-','LineWidth',1.6);
    plot(years,R.exchange(j).annual(:,1)/1000,'-','Color',[.48 .28 .57],'LineWidth',1.6);
    plot(years,R.exchange(j).annual(:,2)/1000,'--','Color',[.08 .32 .75],'LineWidth',1.6);
    plot(years,R.exchange(j).annual(:,3)/1000,':','Color',[.70 .12 .13],'LineWidth',1.6);
    if j==1,title('Scandinavia','FontWeight','normal');else,title('United States','FontWeight','normal');end
    legend('Own parameters','Exchange r_0','Exchange \beta','Exchange R(t)', ...
       'Location','northoutside','Box','off','FontSize',11);
    xlabel('Year');ylabel('Thousands of deaths per year');tidy(years);
end
exportFigure(h,'FigS3_road_exchange_comparison',out);
% Table S9: cumulative modeled fatalities, 1950--2023, and percentage
% changes relative to each region's own fitted parameters.
rows={}; names={'Scandinavia','United States'};
for j=1:2
    rows(end+1,:)={names{j},sprintf('%.0f',sum(R.exchange(j).baseline)), ...
        sprintf('%.0f',R.exchange(j).totals(1)),sprintf('%+.1f',R.exchange(j).percent(1)), ...
        sprintf('%.0f',R.exchange(j).totals(2)),sprintf('%+.1f',R.exchange(j).percent(2)), ...
        sprintf('%.0f',R.exchange(j).totals(3)),sprintf('%+.1f',R.exchange(j).percent(3))}; %#ok<AGROW>
end
writeTableFiles(out,'TableS9_road_exchange', ...
    {'Region','Own','r0 exchange','r0 change (%)','beta exchange', ...
     'beta change (%)','R(t) exchange','R(t) change (%)'},rows);
end


function A=makeAI(C,F,D,out,cfg)
% Six historical regulatory strengths under three capacity growth assumptions.
counts=load(fullfile(D,'ai_incidents.txt'));
I25=counts(counts(:,1)==2025,2);
D25=sum(counts(counts(:,1)<=2025,2));
E25=155; E24=E25/1.5; E30=465;
rates=[.036 .05 .10]; growth=log(1+rates); gref=growth(1);
Kref=fzero(@(K) aiEnergy(2030,K,aiAlpha(K,E24,E25,gref),E25,gref)-E30,[200 10000]);
a=aiAlpha(Kref,E24,E25,gref); Kv25=(I25/E25)*Kref;
A.Kv25=Kv25;A.alpha=a;A.I25=I25;A.D25=D25;
assert(max(abs(aiEnergy([2024 2025 2030],Kref,a,E25,gref)-[E24 E25 E30]))<1e-7);
beta=zeros(6,1);
for k=1:6, beta(k)=F{k}.q(6)/F{k}.q(1); end
assert(all(beta>0));
names={'Lead in gasoline','Asbestos','Tobacco','Chlorofluorocarbons', ...
       'Road deaths, Scandinavia','Road deaths, United States'};
shortNames={'Lead','Asbestos','Tobacco','CFC','Scandinavian roads','US roads'};
keys={'lead','asbestos','tobacco','cfc','scandinavia','us'};
t=(2025:.1:2040)'; idx2030=round((2030-2025)/.1)+1;
A.K=Kref; A.Kv=Kv25; A.I25=I25; A.D25=D25; A.E25=E25;
A.donor=beta; A.impliedCapacity=Kref; A.capacityGrowth=rates; A.alpha=a;
A.summary=zeros(18,10); A.summaryCase=cell(18,1); A.scenario=cell(1,3);
for j=1:3
    g=growth(j);
    [I,Damage,response]=simulateAI(t,Kv25,a,beta,cfg.hillExponent,I25,D25,g,cfg.responseTime);
    E=aiEnergy(t,Kref,a,E25,g); capacity=Kref*exp(g*(t-2025));
    incidentCapacity=Kv25*exp(g*(t-2025));
    unregulated=I25*E/E25; noD=D25+cumtrapz(t,unregulated);
    
    assert(all(all(diff(Damage,1,1)>=-1e-8)) && all(all(diff(response,1,1)>=-1e-12)));
    assert(all(all(I>0)) && all(all(I<=unregulated.*(1+1e-8))));
    assert(all(all(I<=incidentCapacity.*(1+1e-8))));
    annual=table(t,E,capacity,incidentCapacity,unregulated,noD, ...
        'VariableNames',{'year','energy_TWh','capacity_energy_TWh', ...
        'capacity_incidents_per_year','incidents_no_regulation','cumulative_no_regulation'});
    for k=1:6
        annual.(['incidents_' keys{k}])=I(:,k);
        annual.(['cumulative_' keys{k}])=Damage(:,k);
        annual.(['regulation_' keys{k}])=response(:,k);
        [p,loc]=max(I(:,k)); row=(j-1)*6+k;
        A.summary(row,:)=[rates(j),beta(k),Kref,Kv25,a,aiEnergy(2030,Kref,a,E25,g), ...
            t(loc),p,I(idx2030,k),I(end,k)];
        A.summaryCase{row}=names{k};
    end
    writetable(annual,fullfile(out,sprintf('ai_growth_%s.csv',strrep(num2str(100*rates(j)),'.','p'))));
    A.scenario{j}=I; A.response{j}=response;
end
S=array2table(A.summary,'VariableNames',{'capacity_growth','beta', ...
    'energy_capacity_2025_TWh_per_year','incident_capacity_2025_per_year','alpha_per_year', ...
    'energy2030_TWh','peak_year','peak_incidents','incidents2030','incidents2040'});
S=addvars(S,string(A.summaryCase),'After','capacity_growth','NewVariableNames','historical_case');
writetable(S,fullfile(out,'ai_scenario_summary.csv'));

writeText(fullfile(out,'ai_energy_assumptions.txt'),sprintf([ ...
    'Reference: E(2024)=%.6f, E(2025)=155, E(2030)=465 TWh/year at 3.6%% growth.\n' ...
    'Capacity growth: 3.6%%, 5%%, 10%%. Initial capacity %.6f TWh/year; alpha %.8f.\n' ...
    'Incidents in 2025: %.0f; cumulative: %.0f. Six historical strengths; no sampling.\n'], ...
    E24,Kref,a,I25,D25));
co=lines(6); styles={'-','--','-.',':','-','--'};
h=newFigure([1380 600],cfg); tl=tiledlayout(h,1,3,'TileSpacing','compact','Padding','compact');
ymax=0;
for j=1:3, ymax=max(ymax,max(A.scenario{j}(:))); end
for j=1:3
    nexttile(tl,j); hold on;
    handles=gobjects(6,1);
    for k=1:6
        handles(k)=plot(t,A.scenario{j}(:,k),'Color',co(k,:),'LineStyle',styles{k},'LineWidth',1.8);
    end
    plot(2025,I25,'ko','MarkerFaceColor','k','MarkerSize',4,'HandleVisibility','off');
    title(sprintf('(%s) Capacity growth: %g%% per year',char('a'+j-1),100*rates(j)), ...
        'FontWeight','normal','FontSize',12);
    xlim([2025 2040]); ylim([0 1.06*ymax]); xlabel('Year');
    if j==1, ylabel('Annual reported AI incidents'); end
    set(gca,'FontSize',11); box off;
end
lg=legend(handles,shortNames,'Orientation','horizontal','NumColumns',3,'Box','off','FontSize',15);
lg.Layout.Tile='south';
exportFigure(h,'Fig5_ai_scenarios',out);
h=newFigure([1380 600],cfg);tl=tiledlayout(h,1,3,'TileSpacing','compact','Padding','compact');
for j=1:3
 nexttile(tl,j);hold on;handles=gobjects(6,1);
 for k=1:6
  handles(k)=plot(t,A.response{j}(:,k),'Color',co(k,:),'LineStyle',styles{k},'LineWidth',1.8);
 end
 title(sprintf('(%s) Capacity growth: %g%% per year',char('a'+j-1),100*rates(j)),'FontWeight','normal');
 xlabel('Year');if j==1,ylabel('Regulatory response rate (per year)');end
 xlim([2025 2040]);box off;
end
lg=legend(handles,shortNames,'Orientation','horizontal','NumColumns',3,'Box','off','FontSize',12);lg.Layout.Tile='south';
exportFigure(h,'FigS2_ai_regulatory_response',out);
end

function a=aiAlpha(K25,E24,E25,g)
% Calibrate growth to the 2024--2025 observations.
assert(K25>165,'Initial AI capacity is too small');
a=fzero(@(aa) ...
    aiEnergy(2024,K25,aa,E25,g)-E24,[0.1,5]);
end


function E=aiEnergy(t,K25,a,E25,g)
% Exact solution with exponentially growing capacity.
dt=t-2025;

if abs(a-g)<1e-9
    denom=exp(-a*dt).*(1/E25+a*dt/K25);
else
    denom=exp(-a*dt)/E25 + ...
        (a/(K25*(a-g)))*(exp(-g*dt)-exp(-a*dt));
end

E=1./denom;
end


function [I,Damage,response]=simulateAI(t,Kv25,a,beta,m,I25,D25,g,tau)
N=numel(beta);dt=t(2)-t(1);nt=numel(t);r0=a*beta(:)';
u=log(I25)*ones(1,N);D=D25*ones(1,N);r=zeros(1,N);
I=zeros(nt,N);Damage=zeros(nt,N);response=zeros(nt,N);
I(1,:)=exp(u);Damage(1,:)=D;
for n=2:nt
 tm=t(n-1);
 [a1,b1,c1]=aiRHS(u,D,r,tm,Kv25,a,r0,m,g,tau);
 [a2,b2,c2]=aiRHS(u+dt*a1/2,D+dt*b1/2,r+dt*c1/2,tm+dt/2,Kv25,a,r0,m,g,tau);
 [a3,b3,c3]=aiRHS(u+dt*a2/2,D+dt*b2/2,r+dt*c2/2,tm+dt/2,Kv25,a,r0,m,g,tau);
 [a4,b4,c4]=aiRHS(u+dt*a3,D+dt*b3,r+dt*c3,tm+dt,Kv25,a,r0,m,g,tau);
 u=u+dt*(a1+2*a2+2*a3+a4)/6;D=D+dt*(b1+2*b2+2*b3+b4)/6;r=r+dt*(c1+2*c2+2*c3+c4)/6;
 I(n,:)=exp(u);Damage(n,:)=D;response(n,:)=r;
end
end
function [du,dd,dr]=aiRHS(u,D,r,t,Kv25,a,r0,m,g,tau)
Kv=Kv25*exp(g*(t-2025));z=(a*max(D,0)/Kv25).^m;
target=r0.*(-expm1(-z));v=exp(max(min(u,300),-500));
du=a*(1-v./Kv)-r;dd=v;dr=(target-r)/tau;
end
function R=makeRoadUseData(paperDir,out)
% US vehicle travel and fatality rate, 1950--2024 (quoted in the text of the paper).
raw=fullfile(paperDir,'Data','road_use_fhwa_us_1950_2024.csv');
assert(isfile(raw),'Missing US road-use source data.');
D=readtable(raw);
assert(all(D.year(:)==(1950:2024)'));
rate=100*D.fatalities./D.vmt_million_miles;
R.data=D;
writetable(table(D.year, D.vmt_million_miles./1000,rate, ...
 'VariableNames',{'year','billion_vehicle_miles_per_year', ...
 'deaths_per_100m_vehicle_miles'}), ...
 fullfile(out,'road_use_activity_and_risk.csv'));
end



function q=percentileRows(A,p)
x=sort(A,2);z=1+(size(x,2)-1)*p;i=floor(z);
if i>=size(x,2),q=x(:,end);
else,q=(1-(z-i))*x(:,i)+(z-i)*x(:,i+1);end
end

function [v,rate]=solveForced(years,q,initialV,responseYears,responseRate,shift,strength)
% Prescribed fitted response, independent of new damage trajectory.
% Years before original record are assigned zero response.
years=years(:);responseYears=responseYears(:);responseRate=responseRate(:);
assert(all(diff(years)>0) && all(diff(responseYears)>0));
rate=strength*interp1(responseYears,responseRate,years+shift,'linear',0);
rate=max(rate,0);
opts=odeset('RelTol',1e-9,'AbsTol',1e-10,'MaxStep',.2);
fun=@(t,u) q(1)*(1-exp(max(min(u,300),-500))/q(2)) ...
    -strength*max(0,interp1(responseYears,responseRate,t+shift,'linear',0));
sol=ode45(fun,[years(1) years(end)],log(initialV),opts);
u=deval(sol,years)';v=exp(u);
end

function h=newFigure(sz,cfg)
h=figure('Visible',cfg.visible,'Color','w','Units','pixels','Position',[50 50 sz]);
end

function tidy(years)
xlim([years(1) years(end)]); lim=ylim; ylim([0 lim(2)]); box off;
end

function markRegulationMilestones(ax,caseIndex,years)
% Selected historical evidence, information and regulatory events, NOT fitted change-points or
% estimates of causal effects. Stars are numbered consecutively across panels.
% Event descriptions and sources are listed in Table 2 of the paper.
eventYears={ [1965 1973 1985], ...
             [1964 1971 1986], ...
             [1963 1972 1988 2000], ...
             [1974 1978 1987 1990], ...
             [1956 1967 1975 1985], ...
             [1954 1966 1984 2000]};% US traffic: safety law, drinking age, BAC
assert(all(eventYears{caseIndex}>=years(1) & ...
           eventYears{caseIndex}<=years(end)), ...
    'A regulatory marker falls outside the observed period.');
ylim0=ylim(ax); top=ylim0(2)*1.14;
ylim(ax,[0 top]);
% A small margin to keep stars at the final observed year in view.
xlim(ax,[years(1), years(end)+0.035*(years(end)-years(1))]);
% Offset ensures globally unique, sequential labels across the six panels.
previousCounts=cellfun(@numel,eventYears(1:caseIndex-1));
offset=sum(previousCounts);
for i=1:numel(eventYears{caseIndex})
    number=offset+i;
    year=eventYears{caseIndex}(i);
    if caseIndex==1
        fractions = [0.82 0.91 0.72 0.77];
    elseif caseIndex==2
        fractions = [0.91 0.82 0.68];
    else
        fractions = [0.82 0.91 0.87 0.77];
    end
    yStar=fractions(i)*top;
    line(ax,[year year],[0 yStar-0.045*top], ...
         'Color',[0.66 0.66 0.66],'LineStyle',':','LineWidth',0.75, ...
         'HandleVisibility','off');
    text(ax,year,yStar,sprintf('$\\star^{%d}$',number), ...
         'Interpreter','latex','FontSize',13, ...
         'HorizontalAlignment','center','VerticalAlignment','middle', ...
         'Color','k','Clipping','on','HandleVisibility','off');
end
end

function exportFigure(h,name,out)
% Increase the width of every plotted line by one step (+0.4 pt) in all
% figures.  Marker-only observations and the edges of filled bands are
% unaffected. This is purely a visual adjustment, after all computations.
strokes=findall(h,'Type','line');
for ii=1:numel(strokes)
    if ~strcmp(get(strokes(ii),'LineStyle'),'none')
        set(strokes(ii),'LineWidth',get(strokes(ii),'LineWidth')+0.4);
    end
end
figDir=fullfile(fileparts(out),'figures');
exportgraphics(h,fullfile(figDir,[name '.pdf']),'ContentType','vector');
exportgraphics(h,fullfile(figDir,[name '.png']),'Resolution',160);
close(h);
end

function makeTables(C,F,R,D,out,codeDir) %#ok<INUSD>
% Table 1: estimated parameters, m=4 and tau=5 years.
rows={};Q=zeros(6,6);rmse=zeros(6,1);beta=zeros(6,1);p0=zeros(6,1);
for k=1:6
    q=F{k}.q;Q(k,:)=q(1:6);rmse(k)=F{k}.rms;
    beta(k)=F{k}.beta;p0(k)=F{k}.p0;
    rows(end+1,:)={C(k).name,sprintf('%.4f',q(1)),plainNumber(q(2)), ...
      plainNumber(q(6)),plainNumber(q(5)),sprintf('%.4f',F{k}.rms)}; %#ok<AGROW>
end
writeTableFiles(out,'Table1_parameters', ...
 {'Case','alpha (1/yr)','K','r0 (1/yr)','v(t0)','RMS (log scale)'},rows);
T=table(string({C.name})',Q(:,1),Q(:,2),Q(:,4),Q(:,5),Q(:,6),beta,p0,rmse, ...
 'VariableNames',{'Case','alpha','K','m','v0','r0','beta','p0','logRMS'});
writetable(T,fullfile(out,'parameters.csv'));
end

function writeTableFiles(out,name,headers,rows)
% Write one table as CSV and as Markdown to Results/tables.
% headers: 1-by-n cell of strings; rows: m-by-n cell of preformatted strings.
tableDir=fullfile(fileparts(out),'tables');
quote=@(s) csvField(s);
csv=strjoin(cellfun(quote,headers,'UniformOutput',false),',');
md=['| ' strjoin(headers,' | ') ' |' newline ...
    '|' strjoin(repmat({'---'},1,numel(headers)),'|') '|'];
for i=1:size(rows,1)
    csv=[csv newline strjoin(cellfun(quote,rows(i,:),'UniformOutput',false),',')]; %#ok<AGROW>
    md=[md newline '| ' strjoin(rows(i,:),' | ') ' |']; %#ok<AGROW>
end
writeText(fullfile(tableDir,[name '.csv']),[csv newline]);
writeText(fullfile(tableDir,[name '.md']),[md newline]);
end

function s=csvField(s)
if any(s==',') || any(s=='"')
    s=['"' strrep(s,'"','""') '"'];
end
end

function writeText(path,text)
fid=fopen(path,'w'); assert(fid>=0,'Cannot write %s',path);
cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',text);
end
function s=plainNumber(x)
% Display approximately four significant digits without scientific notation.
assert(isfinite(x),'Table parameter must be finite');
if x==0,s='0';return;end
places=3-floor(log10(abs(x)));
y=round(x,places);
s=sprintf('%.*f',max(0,places),y);
if places>0
    s=regexprep(s,'0+$','');
    s=regexprep(s,'\.$','');
end
end
