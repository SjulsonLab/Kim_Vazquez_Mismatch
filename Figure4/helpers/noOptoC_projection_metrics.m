function out=noOptoC_projection_metrics(session,varargin)
% Signed S/Sop/D/Dop projections relative to the SAME no-opto C.
% Input is original Figure4C .offmanifold.session (already repeat-averaged).
% Default: average source z across repeats, subtract Cno, then divide by
% that case's |Dno-Sno|. No midpoint shift; signed locations by default.
% Optional measure='magnitude' takes abs AFTER centering/normalizing.
p=inputParser;
addParameter(p,'measure','signed',@(v)any(strcmp(v,{'signed','magnitude'})));
addParameter(p,'normalization','sdSpan',@(v)any(strcmp(v,{'sdSpan','none'})));
parse(p,varargin{:}); normalization=char(p.Results.normalization);
required={'sessName','ori','zS_no','zC_no','zD_no','zS_op','zD_op'};
if ~isstruct(session)||isempty(session)||~all(isfield(session,required))
    error('CnoProj:Source','Need original Figure4C offmanifold.session with five scalar projections and session/orientation labels.');
end
n=numel(session); z=nan(n,5); name=strings(n,1); ori=nan(n,1); repeat=nan(n,1);
fields={'zS_no','zS_op','zD_no','zD_op','zC_no'};
for k=1:n
    name(k)=string(session(k).sessName); ori(k)=str2double(string(session(k).ori));
    for j=1:5
        value=session(k).(fields{j});
        if ~isnumeric(value)||~isscalar(value)||~isreal(value), error('CnoProj:Projection','Source projections must be real numeric scalars.'); end
        z(k,j)=value;
    end
    if isfield(session,'nRepeatsUsed'), repeat(k)=session(k).nRepeatsUsed; end
end
if any(ismissing(name)|strlength(name)==0)||any(~ismember(ori,[45 135]))
    error('CnoProj:Labels','Need session IDs and orientations 45/135.');
end
labels=table(name,ori,'VariableNames',{'Session','Orientation'});
if height(unique(labels,'rows'))~=n
    error('CnoProj:Repeats','Need ONE repeat-averaged row per session/orientation. Pass source.offmanifold.session, not session_rep.');
end
span=abs(z(:,3)-z(:,1)); signAxis=sign(z(:,3)-z(:,1)); signAxis(signAxis==0)=1;
valid=all(isfinite(z),2); reason=repmat("ok",n,1); reason(~valid)="Nonfinite source projection";
if strcmp(normalization,'sdSpan')
    bad=valid&span<eps; valid(bad)=false; reason(bad)="Zero no-opto S-D normalization span";
end
divisor=ones(n,1); if strcmp(normalization,'sdSpan'), divisor=span; end
projection=nan(n,4); projection(valid,:)=(z(valid,1:4)-z(valid,5)).*signAxis(valid)./divisor(valid);
if strcmp(p.Results.measure,'magnitude'), projection=abs(projection); end
mouse=regexprep(name,'(?i)[_-]day.*$','');
D=table(name,mouse,ori,valid,reason,span,signAxis,repeat,z(:,5), ...
    'VariableNames',{'Session','InferredMouseID','Orientation','Included','Reason','NoOptoSDspan','AxisSign','NSourceRepeats','SourceCnoProjection'});
A=D(valid,{'Session','InferredMouseID','Orientation','NoOptoSDspan','AxisSign','NSourceRepeats'});
A.S=projection(valid,1); A.SOpto=projection(valid,2); A.D=projection(valid,3); A.DOpto=projection(valid,4);
A.Cno=zeros(height(A),1);
if isempty(A), error('CnoProj:NoCases','No finite cases available; inspect source projections and normalization span.'); end
rows=cell(6,1); count=0;
for component=["S","D"]
    for angle=[0 45 135]
        B=A; if angle~=0, B=B(B.Orientation==angle,:); end
        a=B.(char(component)); b=B.(char(component+"Opto")); d=b-a; N=numel(d);
        effect=mean(d); se=std(d)/sqrt(N); t=NaN; P=NaN; lo=NaN; hi=NaN; status="ok";
        if N<2, status="Fewer than two pairs";
        elseif se<=eps(max([1;abs(d)])), status="Zero standard error; inference undefined";
        else
            t=effect/se; P=2*tcdf(-abs(t),N-1); critical=tinv(.975,N-1);
            lo=effect-critical*se; hi=effect+critical*se;
        end
        df=N-1; if N<2, df=NaN; end
        r=struct('Component',component,'Orientation',angle,'NPairs',N, ...
            'NSession',numel(unique(B.Session)),'NMouse',numel(unique(B.InferredMouseID)), ...
            'MeanNo',mean(a),'MeanOpto',mean(b),'EffectOptoMinusNo',effect,'SE',se,'t',t,'df',df, ...
            'PValue',P,'CI95Low',lo,'CI95High',hi,'Test',"Two-sided paired t-test", ...
            'Correction',"None; exploratory",'Status',status);
        count=count+1; rows{count}=r;
    end
end
T=struct2table(vertcat(rows{:}));
out=struct('caseData',A,'diagnostics',D,'statistics',T,'pooled',T(T.Orientation==0,:));
out.metadata=struct('measure',p.Results.measure,'reference','Same no-opto C for all four projections; Cno=0 by subtraction; Copto never used for recentering', ...
    'normalization',normalization,'order','Source raw scalar projections averaged across repeats FIRST, then center/normalize, as original Figure4C', ...
    'sign','No-opto D>S polarity from source projections; preserve signed locations and endpoint crossings; do not force S/D to +/-0.5', ...
    'experimentalUnit','Session x orientation; 45/135 separate; no session/mouse response averaging; source repeats not biological N', ...
    'inference','Raw paired Student t on signed opto shifts; independence/approximate normality of differences assumed; within-session/mouse dependence unmodeled; no multiplicity correction', ...
    'limits','Original source fits S-D axis and evaluates baseline with the same responses; descriptive in-sample projection, not held-out evidence. Signed shifts differ from changes in absolute distance to C');
if strcmp(p.Results.measure,'magnitude')
    out.metadata.sign='Absolute Cno-relative centroid projection; axis polarity discarded; not mean single-trial magnitude';
    out.metadata.inference='Raw two-sided paired Student t on opto-minus-no absolute projections; nesting unmodeled; no multiplicity correction';
end
end
