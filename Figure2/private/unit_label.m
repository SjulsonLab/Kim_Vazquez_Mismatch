function label=unit_label(unit,isGain)
if strcmp(unit,'animal')
    label='Mouse averages';
elseif strcmp(unit,'legacy')&&isGain
    label='Orientation–session observations';
else
    label='Session averages';
end
end
