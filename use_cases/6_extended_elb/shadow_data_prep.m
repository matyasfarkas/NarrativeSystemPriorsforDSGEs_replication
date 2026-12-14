% Extract shadow/actual fed funds from Zoltan's file, quarterly, align to model.
here=fileparts(mfilename('fullpath'));
T=readtable(fullfile(here,'..','..','data','Shadow Rate VAR by Zoltan.xlsx'),'Sheet','Monthly_1973','VariableNamingRule','preserve');
vn=T.Properties.VariableNames; disp(vn(1:12));
num=@(c) (iscell(c)).*0 + 0; % placeholder
tonum=@(c) iscell(c)*1;
yr=T.year; mo=T.month;
getn=@(nm) local_num(T.(nm));
iff=getn('iff'); ish=getn('iff_shadow'); iac=getn('iff_actual');
key=yr*4+ceil(mo/3); uk=unique(key); Q=numel(uk);
qd=zeros(Q,1);qsh=zeros(Q,1);qac=zeros(Q,1);qif=zeros(Q,1);
for i=1:Q
  m=key==uk(i); y0=floor(uk(i)/4); q0=uk(i)-y0*4; if q0==0,q0=4;y0=y0-1;end
  qd(i)=y0+(q0-1)/4; qsh(i)=mean(ish(m),'omitnan'); qac(i)=mean(iac(m),'omitnan'); qif(i)=mean(iff(m),'omitnan');
end
fprintf('Quarterly: %d q, %.2f..%.2f\n',Q,qd(1),qd(end));
fprintf('Annualized (actual | shadow | merged iff):\n');
for y=[2007 2009 2011 2013 2014 2015 2020.25 2021]
  i=find(abs(qd-y)<0.01,1); if ~isempty(i),fprintf('  %.2f: %6.2f | %6.2f | %6.2f\n',y,qac(i),qsh(i),qif(i)); end
end
D=load('usmodel_data_extended_with_emobs.mat'); robs=D.robs(:); Tm=numel(robs);
dmod=1947.5+(0:Tm-1)'*0.25;
i04=find(abs(dmod-2004)<0.01,1); j04=find(abs(qd-2004)<0.01,1);
fprintf('\n2004Q1: model robs=%.3f  iff_actual/4=%.3f  ratio=%.3f\n',robs(i04),qac(j04)/4,robs(i04)/(qac(j04)/4));
i14=find(abs(dmod-2014)<0.01,1); j14=find(abs(qd-2014)<0.01,1);
fprintf('2014Q1: model robs=%.3f  iff_actual/4=%.3f  iff_shadow/4=%.3f\n',robs(i14),qac(j14)/4,qsh(j14)/4);
save(fullfile(here,'shadow_quarterly.mat'),'qd','qsh','qac','qif');
fprintf('Saved shadow_quarterly.mat\n');


function v=local_num(c)
    if iscell(c); v=str2double(c); else; v=double(c); end
end
