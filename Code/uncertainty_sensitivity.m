clear all; close all;
% Local parameter identifiability and m/tau sensitivity; called by run_all.
% Reuses the existing m=4 response-time fits and the original observations.
codeDir=fileparts(mfilename('fullpath'));paperDir=fileparts(codeDir);
out=fullfile(paperDir,'Results','numerical');
tableDir=fullfile(paperDir,'Results','tables');
L=load(fullfile(out,'results_dynamic_m4_tau5.mat'),'fits','cases','cfg','results');
C=L.cases;cfg=L.cfg;reference=L.fits;A=L.results.ai;
M=[2 4 6];T=[2 5 10]; prior=readtable(fullfile(out,'response_time_historical.csv'),'TextType','string');
baseAI=readtable(fullfile(out,'ai_scenario_summary.csv'),'TextType','string');
baseTrajectory=readtable(fullfile(out,'ai_growth_3p6.csv'));
keys={'lead','asbestos','tobacco','cfc','scandinavia','us'};referenceMaxError=0;

assert(numel(C)==6 && A.I25==452 && A.D25==1393);
% All parameters are differentiated on a log scale. No statistical noise
% model is assumed; inverse-Jacobian correlations describe local geometry.
local=cell(6,14); directional=cell(6,12); Jall=cell(6,1);
for k=1:6
 c=C(k);q=reference{k}.q;theta=log(q([1 2 5 6]));h=1e-4;J=zeros(numel(c.v),4);
 for j=1:4
  e=zeros(1,4);e(j)=h; qp=putParams(q,exp(theta+e));qm=putParams(q,exp(theta-e));
  lp=solveAccurate(c,qp,c.year,qp(6),0,1e-10);lm=solveAccurate(c,qm,c.year,qm(6),0,1e-10);
  J(:,j)=(lp-lm)/(2*h);
 end
 [~,S,V]=svd(J,0);sing=diag(S); cov=V*diag(1./sing.^2)*V';scale=sqrt(diag(cov));corr=cov./(scale*scale');
 [~,col]=min(sing);direction=V(:,col)';
 [low,high]=directionLimits(theta,direction,c.lo,c.hi);
 pminus=weakEndpoint(c,q,theta,direction,low,reference{k}.rms);
 pplus=weakEndpoint(c,q,theta,direction,high,reference{k}.rms);
 lowq=exp(theta+pminus*direction); highq=exp(theta+pplus*direction);
 local(k,:)={c.name,sing(1)/sing(end),sing(end),corr(2,4),corr(1,2),corr(1,4),corr(1,3),corr(2,3),corr(3,4),reference{k}.rms,scale(1),scale(2),scale(3),scale(4)};
 directional(k,:)={c.name,pminus,pplus,lowq(1)/q(1),highq(1)/q(1),lowq(2)/q(2),highq(2)/q(2),lowq(3)/q(5),highq(3)/q(5),lowq(4)/q(6),highq(4)/q(6),1.05};Jall{k}=J;
 fprintf('Local %-27s condition %.4g, corr(K,r0) %+.3f; K factors %.3g to %.3g; r0 factors %.3g to %.3g\n',c.name,sing(1)/sing(end),corr(2,4),lowq(2)/q(2),highq(2)/q(2),lowq(4)/q(6),highq(4)/q(6));
end
localT=cell2table(local,'VariableNames',{'case_name','condition_number','smallest_singular_value','corr_K_r0','corr_alpha_K','corr_alpha_r0','corr_alpha_v0','corr_K_v0','corr_v0_r0','reference_logRMS','inverse_sensitivity_alpha','inverse_sensitivity_K','inverse_sensitivity_v0','inverse_sensitivity_r0'});
dirT=cell2table(directional,'VariableNames',{'case_name','negative_step','positive_step','alpha_factor_negative','alpha_factor_positive','K_factor_negative','K_factor_positive','v0_factor_negative','v0_factor_positive','r0_factor_negative','r0_factor_positive','rms_ratio_limit'});
writetable(localT,fullfile(out,'uncertainty_local_jacobian.csv'));writetable(dirT,fullfile(out,'uncertainty_weak_direction.csv'));
rows=cell(54,13);ix=0;summary=cell(9,10);ixs=0;opts=cfg;opts.starts=20*ones(1,6);opts.polishCandidates=5;opts.polishRestarts=2;
for m=M
 for tau=T
  ix0=ix; beta=zeros(6,1);rms=zeros(6,1);peakYears=zeros(6,1);peaks=zeros(6,1);
  for k=1:6
   c=C(k);opts.hillExponent=m;opts.responseTime=tau;
   if m==4
    idx=find(prior.tau_years==tau & prior.case_name==string(c.name));assert(numel(idx)==1);
    row=prior(idx,:);q=[row.alpha row.K row.K/row.alpha 4 row.v0 row.r0 tau];
   else
    idx=find(prior.tau_years==tau & prior.case_name==string(c.name));row=prior(idx,:);
    c.initial=[row.alpha row.K row.v0 row.r0];f=fitCase(c,opts,k);q=f.q;
   end
   [lv,d,rate]=solveAccurate(c,q,c.year,q(6),0,1e-10);err=sqrt(mean((lv-log(c.v)).^2));
   [lv2,~,~]=solveAccurate(c,q,c.year,q(6),0,1e-11);conv=max(abs(lv-lv2));assert(conv<1e-5);
   if m==4,assert(abs(err-row.logRMS)<1e-5);end
   if m==4 && tau==5,assert(max(abs(q-reference{k}.q)./max(1,abs(q)))<1e-8);end
   beta(k)=q(6)/q(1);rms(k)=err;t=(2025:.1:2040)';
   [v,damage,response]=simulateAIAdaptive(t,A.Kv25,A.alpha,beta(k),m,A.I25,A.D25,log(1.036),tau,1e-8,.1);
   [vFine,~,~]=simulateAIAdaptive(t,A.Kv25,A.alpha,beta(k),m,A.I25,A.D25,log(1.036),tau,1e-10,.05);
   relconv=max(abs(v-vFine))/max(vFine);assert(relconv<1e-4 && response(1)==0);
   [peaks(k),loc]=max(v);peakYears(k)=t(loc);ix=ix+1;
   rows(ix,:)={m,tau,c.name,q(1),q(2),q(5),q(6),beta(k),err,peakYears(k),peaks(k),relconv,conv};
   if m==4 && tau==5
    b=baseAI(baseAI.capacity_growth==.036 & baseAI.historical_case==string(c.name),:);assert(height(b)==1);
    assert(abs(b.peak_year-peakYears(k))<1e-8 && abs(b.peak_incidents-peaks(k))<1e-3);
    fields={'incidents_','cumulative_','regulation_'};computed={v,damage,response};
    for j=1:3
     baseline=baseTrajectory.([fields{j} keys{k}]);
     referenceMaxError=max(referenceMaxError,max(abs(computed{j}-baseline))/max(1,max(abs(baseline))));
    end
    assert(referenceMaxError<1e-5,'Reference AI trajectories differ from run_all');

   end
   fprintf('m=%d tau=%d %-27s rms %.5g beta %.5g AI peak %.1f %.1f\n',m,tau,c.name,err,beta(k),peakYears(k),peaks(k));
  end
  ixs=ixs+1;summary(ixs,:)={m,tau,min(rms),max(rms),min(beta),max(beta),min(peakYears),max(peakYears),min(peaks),max(peaks)};
 end
end
allT=cell2table(rows,'VariableNames',{'m','tau_years','case_name','alpha','K','v0','r0','beta','logRMS','AI_peak_year','AI_peak_incidents','AI_refinement_error','historical_tolerance_error'});
sumT=cell2table(summary,'VariableNames',{'m','tau_years','min_logRMS','max_logRMS','min_beta','max_beta','earliest_peak','latest_peak','min_peak','max_peak'});
writetable(allT,fullfile(out,'uncertainty_sensitivity_all.csv'));writetable(sumT,fullfile(out,'uncertainty_sensitivity_summary.csv'));
byCase=cell(6,7);
for k=1:6
 z=allT(strcmp(allT.case_name,C(k).name),:);
 byCase(k,:)={C(k).name,min(z.beta),max(z.beta),min(z.AI_peak_year),max(z.AI_peak_year),min(z.AI_peak_incidents),max(z.AI_peak_incidents)};
end
caseT=cell2table(byCase,'VariableNames',{'case_name','min_beta','max_beta','earliest_peak','latest_peak','min_peak','max_peak'});
writetable(caseT,fullfile(out,'uncertainty_sensitivity_by_case.csv'));

save(fullfile(out,'uncertainty_analysis.mat'),'localT','dirT','allT','sumT','Jall','referenceMaxError');
fprintf('Maximum scaled reference trajectory difference: %.4g\n',referenceMaxError);
% Table S11: ranges across the six historical cases for each (m, tau).
headers={'m','tau (years)','Log-RMS','beta','Peak year','Peak incidents'};
csv=strjoin(headers,',');
md=['| ' strjoin(headers,' | ') ' |' newline '|' strjoin(repmat({'---'},1,numel(headers)),'|') '|'];
for i=1:height(sumT)
 cells={sprintf('%d',sumT.m(i)),sprintf('%d',sumT.tau_years(i)), ...
  sprintf('%.3f-%.3f',sumT.min_logRMS(i),sumT.max_logRMS(i)), ...
  sprintf('%.2f-%.2f',sumT.min_beta(i),sumT.max_beta(i)), ...
  sprintf('%.1f-%.1f',sumT.earliest_peak(i),sumT.latest_peak(i)), ...
  sprintf('%.0f-%.0f',sumT.min_peak(i),sumT.max_peak(i))};
 csv=[csv newline strjoin(cells,',')]; %#ok<AGROW>
 md=[md newline '| ' strjoin(cells,' | ') ' |']; %#ok<AGROW>
end
writeText(fullfile(tableDir,'TableS11_sensitivity_m_tau.csv'),[csv newline]);
writeText(fullfile(tableDir,'TableS11_sensitivity_m_tau.md'),[md newline]);
fprintf('Finished: %d refitted/reused histories and AI scenarios.\n',height(allT));

function writeText(path,text)
fid=fopen(path,'w'); assert(fid>=0,'Cannot write %s',path);
cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',text);
end

function [I,D,R]=simulateAIAdaptive(t,Kv25,a,beta,m,I25,D25,g,tau,tol,maxStep)
% Adaptive implicit solver handles large fitted beta in sensitivity cases.
opts=odeset('RelTol',tol,'AbsTol',[tol tol*100 tol],'MaxStep',maxStep);
[~,Y]=ode15s(@(t,y) aiVector(t,y,Kv25,a,beta,m,g,tau),t,[log(I25);D25;0],opts);
I=exp(Y(:,1));D=Y(:,2);R=Y(:,3);
assert(all(isfinite(I)) && all(diff(D)>=-1e-5) && all(R>=-1e-7));
end
function dy=aiVector(t,y,Kv25,a,beta,m,g,tau)
v=exp(max(y(1),-745));d=max(y(2),0);r=y(3);
target=a*beta*(-expm1(-(a*d/Kv25)^m));
dy=[a*(1-v/(Kv25*exp(g*(t-2025))))-r;v;(target-r)/tau];
end

function q=putParams(q,p)
q(1)=p(1);q(2)=p(2);q(3)=q(2)/q(1);q(5)=p(3);q(6)=p(4);
end
function [low,high]=directionLimits(theta,direction,lo,hi)
lo=log(lo);hi=log(hi);low=-inf;high=inf;
for j=1:4
 if abs(direction(j))<1e-14,continue;end
 u=(lo(j)-theta(j))/direction(j);v=(hi(j)-theta(j))/direction(j);
 low=max(low,min(u,v));high=min(high,max(u,v));
end
end
function step=weakEndpoint(c,q,theta,direction,limit,baseline)
% Largest scanned step toward bound whose log-RMS stays within 5% of baseline.
% A directional scan is not a profile likelihood or confidence interval.
step=0;last=0;for f=linspace(0,1,81)
 z=limit*f;qq=putParams(q,exp(theta+z*direction));lv=solveAccurate(c,qq,c.year,qq(6),0,1e-9);r=sqrt(mean((lv-log(c.v)).^2));
 if r>1.05*baseline
  left=last;right=z;
  for j=1:30
   mid=(left+right)/2;qq=putParams(q,exp(theta+mid*direction));lv=solveAccurate(c,qq,c.year,qq(6),0,1e-9);r=sqrt(mean((lv-log(c.v)).^2));
   if r<=1.05*baseline,left=mid;else,right=mid;end
  end
  step=left;return
 end
 last=z;step=z;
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

