function out=noOptoC_projection_rmanova(A)
% Match Figure4D: average S/D, then Orientation x Manifold x Opto RMANOVA;
% also Manifold x Opto after averaging available orientations per SESSION.
% Also adds exploratory Manifold x Opto with session x orientation as the
% repeated unit (e.g.14 cases from7 sessions); nesting is unmodeled.
% Never infer pairing by row order.
fields={'Session','InferredMouseID','Orientation','OnS','OnSOpto','OnD','OnDOpto', ...
    'OffS','OffSOpto','OffD','OffDOpto'};
if ~istable(A)||isempty(A)||~all(ismember(fields,A.Properties.VariableNames))
    error('CnoProj:ANOVAData','Need nonempty ON/OFF caseData table with session/orientation IDs.');
end
session=string(A.Session); mouse=string(A.InferredMouseID); angle=A.Orientation;
if any(~ismember(angle,[45 135]))||any(ismissing(session)|strlength(session)==0)
    error('CnoProj:ANOVALabels','Need valid sessions and orientations 45/135.');
end
if height(unique(table(session,angle),'rows'))~=height(A)
    error('CnoProj:ANOVADuplicates','Only one averaged observation per session/orientation is allowed.');
end
names=unique(session,'stable'); n=numel(names); mice=strings(n,1); W=nan(n,2,4);
Y=[(A.OnS+A.OnD)/2,(A.OnSOpto+A.OnDOpto)/2, ...
   (A.OffS+A.OffD)/2,(A.OffSOpto+A.OffDOpto)/2];
for k=1:n
    idx=session==names(k); ids=unique(mouse(idx));
    if numel(ids)~=1, error('CnoProj:ANOVAMouse','Inconsistent inferred mouse IDs within a session.'); end
    mice(k)=ids;
    for ori=1:2
        j=find(idx&angle==45+90*(ori-1));
        if ~isempty(j), W(k,ori,:)=reshape(Y(j,:),1,1,4); end
    end
end
X3=[W(:,1,1),W(:,1,2),W(:,1,3),W(:,1,4),W(:,2,1),W(:,2,2),W(:,2,3),W(:,2,4)];
X2=reshape(mean(W,2,'omitnan'),n,4);
valid3=all(isfinite(X3),2); valid2=all(isfinite(X2),2);
vars3={'O45_On_NoOpto','O45_On_Opto','O45_Off_NoOpto','O45_Off_Opto', ...
    'O135_On_NoOpto','O135_On_Opto','O135_Off_NoOpto','O135_Off_Opto'};
vars2={'On_NoOpto','On_Opto','Off_NoOpto','Off_Opto'};
within3=table(categorical([45;45;45;45;135;135;135;135]), ...
    categorical({'On';'On';'Off';'Off';'On';'On';'Off';'Off'}), ...
    categorical({'NoOpto';'Opto';'NoOpto';'Opto';'NoOpto';'Opto';'NoOpto';'Opto'}), ...
    'VariableNames',{'Orientation','Manifold','Opto'});
within2=within3(1:4,{'Manifold','Opto'});
terms3=["Orientation","Manifold","Opto","Orientation:Manifold", ...
    "Orientation:Opto","Manifold:Opto","Orientation:Manifold:Opto"];
terms2=["Manifold","Opto","Manifold:Opto"];
out.orientation_manifold_opto=run_model(X3,valid3,names,mice,vars3,within3, ...
    'Orientation*Manifold*Opto',terms3);
out.manifold_opto_orientation_averaged=run_model(X2,valid2,names,mice,vars2,within2, ...
    'Manifold*Opto',terms2);
validCase=all(isfinite(Y),2);
out.manifold_opto_session_orientation=run_model(Y,validCase,session,mouse,vars2,within2, ...
    'Manifold*Opto',terms2,angle);
out.n_cases_two_factor=sum(validCase);
reasonCase=repmat("Included",height(A),1); reasonCase(~validCase)="Nonfinite averaged response";
out.caseDiagnostics=table(session,mouse,angle,validCase,reasonCase, ...
    'VariableNames',{'Session','InferredMouseID','Orientation','Included','Reason'});
out.n_sessions_three_factor=sum(valid3); out.n_sessions_two_factor=sum(valid2);
nOri=sum(all(isfinite(W),3),2);
reason3=repmat("Included",n,1); reason3(~valid3)="Missing/nonfinite orientation or condition";
reason2=repmat("Included",n,1); reason2(~valid2)="No finite orientation mean for one or more conditions";
out.diagnostics=table(names,mice,nOri,valid3,reason3,valid2,reason2, ...
    'VariableNames',{'Session','InferredMouseID','NCompleteOrientations','IncludedThreeFactor','ReasonThreeFactor','IncludedTwoFactor','ReasonTwoFactor'});
out.metadata=struct('referenceImplementation','fig3_fig4_response_size_v2.m Figure4 RMANOVAs', ...
    'responseType','S and D averaged within each session/orientation/space/opto cell BEFORE ANOVA; signed and magnitude analyzed separately', ...
    'experimentalUnit','First two models: session. Added case model: session x orientation. No mouse averaging; session/orientation/mouse nesting unmodeled', ...
    'threeFactor','Orientation(45/135) x Manifold(ON/OFF) x Opto(no/opto), all within session; complete-case sessions', ...
    'twoFactor','Manifold x Opto after averaging available orientations within session (omitnan), as Figure4D; may retain a session with only one orientation', ...
    'caseModel','Exploratory Manifold x Opto without averaging orientations, repeated unit=session x orientation; treats cases as independent despite shared sessions/mice; no Orientation factor', ...
    'inference','fitrm intercept-only between-session model; ranova full factorial within model; raw P, no multiplicity correction; each factor has two levels', ...
    'limitations','ON/OFF use separate no-opto S-D span scales; interaction concerns normalized axis projections, not global population amplitude. Signed S/D averaging can cancel opposing shifts. In-sample axes; no equivalence claim from nonsignificance');
end
function model=run_model(X,valid,session,mouse,variables,within,withinFormula,terms,angle)
if nargin<9, angle=[]; end
T=array2table(X(valid,:),'VariableNames',variables); n=height(T);
unit="Session"; if ~isempty(angle), unit="Session x orientation"; end
ids=table(session(valid),mouse(valid),'VariableNames',{'Session','InferredMouseID'});
if ~isempty(angle), ids.Orientation=angle(valid); end
model=struct('table',table(),'effects',table(),'sourceData',[ids,T], ...
    'withinDesign',within,'nSubjects',n,'subjectUnit',unit, ...
    'nSessions',numel(unique(session(valid))),'nMice',numel(unique(mouse(valid))), ...
    'status',"Not fitted",'errorIdentifier',"",'errorMessage',"");
if n<2
    model.status="Fewer than two eligible sessions";
    if ~isempty(angle), model.status="Fewer than two eligible session-orientation cases"; end
    return;
end
if exist('fitrm','file')~=2
    model.status="Statistics Toolbox fitrm/ranova unavailable";
    warning('CnoProj:ANOVAUnavailable','%s; plot and paired tests are retained.',model.status); return;
end
try
    rm=fitrm(T,[variables{1} '-' variables{end} ' ~ 1'],'WithinDesign',within);
    R=ranova(rm,'WithinModel',withinFormula); model.table=R;
    rows=cell(numel(terms),1);
    for k=1:numel(terms)
        effect="(Intercept):"+terms(k); residual="Error("+terms(k)+")";
        i=find(string(R.Properties.RowNames)==effect); j=find(string(R.Properties.RowNames)==residual);
        if numel(i)~=1||numel(j)~=1, error('CnoProj:ANOVARows','Missing or ambiguous effect/error row for %s.',terms(k)); end
        ss=R.SumSq(i); errorSS=R.SumSq(j); eta=ss/(ss+errorSS);
        rows{k}=struct('Effect',terms(k),'F',R.F(i),'DF1',R.DF(i),'DF2',R.DF(j), ...
            'PValue',R.pValue(i),'SumSq',ss,'ErrorSumSq',errorSS,'PartialEtaSquared',eta, ...
            'NSubjects',n,'SubjectUnit',unit,'NSessions',model.nSessions,'NMice',model.nMice,'Correction',"None; exploratory");
    end
    model.effects=struct2table(vertcat(rows{:})); model.status="ok";
catch ME
    model.status="ANOVA failed; inspect errorMessage";
    model.errorIdentifier=string(ME.identifier); model.errorMessage=string(ME.message);
    warning('CnoProj:ANOVAFailed','%s: %s. Plot and paired tests are retained.',withinFormula,ME.message);
end
end
