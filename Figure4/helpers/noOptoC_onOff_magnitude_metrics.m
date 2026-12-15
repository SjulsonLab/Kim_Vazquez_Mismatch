function out=noOptoC_onOff_magnitude_metrics(onSession,offSession,varargin)
% Eight Cno-relative centroid projections on ON/OFF S-D axes.
% Default magnitude; optional measure='signed' preserves direction.
% Each space uses its OWN no-opto S-D span for BOTH states. Source scalar z
% values are repeat-averaged first; this is not a single-trial vector norm.
p=inputParser;
addParameter(p,'measure','magnitude',@(v)any(strcmp(v,{'magnitude','signed'})));
addParameter(p,'normalization','sdSpan',@(v)any(strcmp(v,{'sdSpan','none'})));
parse(p,varargin{:}); normMode=p.Results.normalization; measure=p.Results.measure;
a=noOptoC_projection_metrics(onSession,'normalization',normMode,'measure',measure);
b=noOptoC_projection_metrics(offSession,'normalization',normMode,'measure',measure);
key=@(T)T.Session+"|"+string(T.Orientation);
[~,ia,ib]=intersect(key(a.caseData),key(b.caseData),'stable');
ra=a.caseData.NSourceRepeats(ia); rb=b.caseData.NSourceRepeats(ib);
matchedRepeats=(isnan(ra)&isnan(rb))|(isfinite(ra)&isfinite(rb)&ra==rb);
ia=ia(matchedRepeats);
if isempty(ia), error('CnoProj:NoMatchedSpaces','No matched finite ON/OFF cases with equal source repeat counts.'); end
keys=key(a.caseData(ia,:));
% Recompute inference on the same eligible cases across all eight groups.
onKeys=string({onSession.sessName})'+"|"+string({onSession.ori})';
offKeys=string({offSession.sessName})'+"|"+string({offSession.ori})';
[~,onIdx]=ismember(keys,onKeys); [~,offIdx]=ismember(keys,offKeys);
x=noOptoC_projection_metrics(onSession(onIdx),'normalization',normMode,'measure',measure);
y=noOptoC_projection_metrics(offSession(offIdx),'normalization',normMode,'measure',measure);
A=x.caseData(:,{'Session','InferredMouseID','Orientation','NSourceRepeats'});
A.OnNoOptoSDspan=x.caseData.NoOptoSDspan; A.OffNoOptoSDspan=y.caseData.NoOptoSDspan;
for f={'S','SOpto','D','DOpto'}
    A.(['On' f{1}])=x.caseData.(f{1}); A.(['Off' f{1}])=y.caseData.(f{1});
end
D1=a.diagnostics; D2=b.diagnostics;
D1.Space=repmat("On",height(D1),1); D2.Space=repmat("Off",height(D2),1);
D=[D1;D2]; removed=D.Included&~ismember(key(D),keys);
D.Included(removed)=false;
D.Reason(removed)="Missing/invalid counterpart or unequal source repeat counts";
x.statistics.Space=repmat("On",height(x.statistics),1);
y.statistics.Space=repmat("Off",height(y.statistics),1);
T=[x.statistics;y.statistics];
out=struct('caseData',A,'diagnostics',D,'statistics',T,'pooled',T(T.Orientation==0,:));
out.metadata=x.metadata;
out.metadata.reference='Both states and S/D share no-opto C in each space; Copto never used for recentering';
out.metadata.axes='ON: normalized Vstim*Vstim''*(Dno-Sno); OFF: normalized (I-Vstim*Vstim'')*(Dno-Sno); same trials and control fit';
out.metadata.normalizationScope='Separate no-opto S-D spans for ON and OFF; each shared by its four groups. Not a common physical scale across spaces';
out.metadata.order='Average source signed z across repetitions FIRST, subtract Cno, divide by same-space no-opto S-D span';
if strcmp(measure,'magnitude'), out.metadata.order=[out.metadata.order ', then abs']; end
out.metadata.commonCases='All eight groups share valid session x orientation cases; equal source repeat counts required across spaces';
out.metadata.limits='In-sample 1D centroid projections, not full ON/OFF residual norms or held-out effects; separate-space tests do not test an ON/OFF interaction';
end
