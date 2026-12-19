function out = blacklight(file)
% Reproduce the published Blacklight Fig. 4b comparison.
% https://blacklight.science/posts/papers-report-rng-data/recipes/PMC12368050/
out = '';
if nargin<1
    [name,folder]=uigetfile('*.csv','Select frequency / PSD file');
    if isequal(name,0), return; end
    file=fullfile(folder,name);
end
[~,label,ext]=fileparts(char(file));
% Read text line by line. A leading instrument record and column labels are OK.
% No resampling, sorting, truncation or dropping malformed interior rows.
lines=splitlines(string(fileread(file)));
lines=strip(erase(lines,char(65279)));
last=find(strlength(lines)>0,1,'last');
assert(~isempty(last),'Empty CSV.');
first=last-1508+1;
assert(first>=1,'Need 1508 data rows.');
for i=1:first-1
    v=str2double(erase(split(lines(i),','),'"'));
    assert(~(numel(v)==2 && all(isfinite(v))),'Extra numeric row at CSV line %d.',i);
end
A=zeros(1508,2);
for i=first:last
    v=str2double(erase(split(lines(i),','),'"'));
    assert(numel(v)==2 && isreal(v) && all(isfinite(v)) && all(v>0), ...
        'Expected two positive numeric fields at CSV line %d. Check headers and data length.',i);
    A(i-first+1,:)=v(:)';
end
f=A(:,1); S=A(:,2);
if any(diff(f)<=0), warning('Frequency not strictly increasing. Original order retained.'); end
fc=f(2:end-1); row=(first+1:last-1)';
y=diff(log10(S),2);
assert(std(y)>0,'Constant second differences: Pearson r is undefined.');
old=rng;
guard=onCleanup(@() rng(old));
rng default
cfg=rng;
assert(strcmpi(cfg.Type,'twister') && isequal(cfg.Seed,0),'Expected default Twister seed 0.');
z=randn(41*101508+1508,1);
clear guard
blk=@(j) z(j*101508+(1:1508));
triple=@(j) blk(j)+blk(j+1)+blk(j+2);
tol=0.015;
out=tempname(pwd);
[ok,msg]=mkdir(out); assert(ok,'%s',msg);
%% Exploratory extension only. 40 candidates, zero-based starts 0:39.
% First 754 original observations for selection, last 754 for validation.
% Drop both differences crossing the boundary. No shared input points.
tr=1:752; te=755:1506;
starts=(0:39)';
rt=zeros(40,1); ra=rt; rh=rt; beta=rt;
for j=1:40
    x=diff(triple(starts(j)),2);
    beta(j)=x(tr)'*y(tr)/(x(tr)'*x(tr));
    rt(j)=pearson(x(tr),y(tr));
    ra(j)=pearson(x,y);
    rh(j)=pearson(x(te),y(te));
end
[~,j]=max(abs(rt));
best=starts(j);
q=beta(j)*diff(triple(best),2);
testR=pearson(y(te),q(te));
predR2=1-sum((y(te)-q(te)).^2)/sum((y(te)-mean(y(te))).^2);
agree=mean(sign(y(te))==sign(q(te)));
writetable(table(starts,starts+2,beta,rt,ra,rh,starts==best, ...
    'VariableNames',{'Start0','End0','TrainSlope','RawTrainR','RawFullR','RawHoldoutR','Selected'}),fullfile(out,'B_all_candidates.csv'));
writetable(table(best,best+2,beta(j),pearson(y(tr),q(tr)),testR,predR2,agree,pearson(y,q), ...
    'VariableNames',{'Start0','End0','TrainSlope','TrainR','HoldoutR','HoldoutPredictionR2','HoldoutSignAgreement','FullR'}),fullfile(out,'B_search_summary.csv'));
writePoints(out,'B_search',row,fc,y,q,tol);
fprintf('B exploratory %d-%d: b=%.8g, holdout r=%.8f, prediction R2=%.8f\n',best,best+2,beta(j),testR,predR2);
blue=[0.04 0.31 0.53]; red=[0.82 0.28 0.11];
h=panel();
subplot(2,2,1); bar(starts,abs(rt),'FaceColor',blue); hold on
plot(best,abs(rt(j)),'o','MarkerFaceColor',red,'MarkerEdgeColor',red);
ylim([0 1.07]); grid on; xlabel('Starting block (zero-based)'); ylabel('|Training r|'); title('Training selection');
subplot(2,2,2); overlay(te(1:50),y,q,blue,red); title('First 50 held-out differences'); xlabel('Difference index');
subplot(2,2,3); compare(q(te),y(te),blue); title(sprintf('Holdout | r = %.7f',testR));
subplot(2,2,4); overlay(te,y,q,blue,red); xlabel('Difference index');
title(sprintf('Holdout prediction | R^2 = %.6f',predR2));
sgtitle(sprintf('Exploratory | %s | selected blocks %d-%d | training b = %.6g',[label ext],best,best+2,beta(j)),'Interpreter','none');
savePanel(h,out,'B_search');
fprintf('Results saved to %s\n',out);
end
function r=pearson(a,b)
C=corrcoef(a,b); r=C(1,2);
end
function writePoints(out,name,row,f,y,p,tol)
T=table((1:numel(y))',row,f,y,p,y-p,abs(y-p),abs(y-p)<=tol, ...
    'VariableNames',{'Index','CenterCSVRow','Hz','ObservedD2','FormulaD2','Residual','AbsResidual','WithinTolerance'});
if strcmp(name,'B_search')
    T.Split=[repmat("Training",752,1);repmat("Boundary",2,1);repmat("Holdout",752,1)];
end
writetable(T,fullfile(out,[name '_points.csv']));
end
function h=panel()
h=figure('Color','w','Units','pixels','Position',[40 60 1140 720]);
end
function overlay(idx,y,p,blue,red)
plot(idx,y(idx),'-','Color',blue); hold on
plot(idx,p(idx),'o','MarkerSize',3,'Color',red); grid on
ylabel('Second difference (log10)'); legend('Observed','Formula','Location','best');
end
function compare(x,y,blue)
plot(x,y,'.','Color',blue); hold on
lim=[min([x(:);y(:)]) max([x(:);y(:)])];
plot(lim,lim,'k--'); grid on; xlabel('Formula'); ylabel('Observed'); axis equal
end
function savePanel(h,out,name)
drawnow;
print(h,fullfile(out,[name '.png']),'-dpng','-r300');
savefig(h,fullfile(out,[name '.fig']));
end
