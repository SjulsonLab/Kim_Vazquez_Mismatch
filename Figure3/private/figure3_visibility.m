function visible=figure3_visibility(r)
visible='on';
if isstruct(r) && isfield(r,'parameters') && isfield(r.parameters,'visible')
    visible=r.parameters.visible;
end
end
