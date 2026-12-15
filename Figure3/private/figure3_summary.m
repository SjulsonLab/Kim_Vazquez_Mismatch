function [S,Y,A,pB,pC]=figure3_summary(r)
if ~isstruct(r)||~isscalar(r)||~isfield(r,'summary')|| ...
        ~all(isfield(r.summary,{'fig3B','fig3D','sessName'}))||~isfield(r.summary.fig3D,'values')
    error('Fig3:Summary','Pass results from Figure3_fromSessions, including summary.fig3B and summary.fig3D.values.');
end
S=r.summary; Y=S.fig3B; A=S.fig3D.values;
if ~isnumeric(Y)||~isnumeric(A)||size(Y,1)<1||size(Y,2)~=3||size(Y,3)~=4|| ...
        size(A,1)~=size(Y,1)||size(A,2)~=3||size(A,3)~=2||numel(S.sessName)~=size(Y,1)
    error('Fig3:Summary','Expected projections [sessions x 3 x 4] and decoding [same sessions x 3 x 2].');
end
if any(A(isfinite(A))<0|A(isfinite(A))>1)
    error('Fig3:Summary','Saved decoding accuracy must be a fraction between zero and one.');
end
pairNames={'pair_D45_S45','pair_D135_S135','pair_D45_S135','pair_D135_S45'};
oriNames={'ori45','ori135'}; spaceNames={'full','on_manifold','off_manifold'};
pB=nan(2,3); pC=nan(4,2);
try
    for i=1:2
        for j=1:3, pB(i,j)=S.fig3D.(oriNames{i}).(spaceNames{j}).aboveChance.p_high; end
    end
    for i=1:4
        pC(i,:)=[S.(pairNames{i}).S_below_C.p_low S.(pairNames{i}).D_above_C.p_high];
    end
catch
    error('Fig3:Summary','One-sided sign-flip P values are missing; use the complete Figure 3 results.');
end
end
