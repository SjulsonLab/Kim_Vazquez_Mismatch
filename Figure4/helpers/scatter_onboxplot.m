function [fig_handle] = scatter_onboxplot(data,x,colors, fig_handle)
%scatter_onboxplot is a function to plot the distribution of points
%scattered around a center point on top of a boxplot, Y axis of the plot is
%the distribution.
% to use: scatter_onboxplot(data,x)
%
% Inputs: data - matrix m x 1 where m is all the data points you want
% plotted.
%         x - m x 1 vector or cell array containing numericals or labels of
%             the x plot, it must follow the groups of points from data. It
%             works the same way as matlab boxplot.
%         colors - matrix of n x 3 containing rgb color code to be used on
%             the plot, n is the number of groups that is being plotted

%TO DO:
% [] Try to plot a black transparent boxplot on top of the cloud points
% [] Allow the user to enter with an array of number for the x

%% function start

%check if both inputs were given.
if nargin<2
    error('This function needs at least 2 inputs')
end
%check how many groups were given
temp_names = unique(x,'stable');

% check whether there was a color code for each group. If no color code was
% given then use HSV colormap to draw colors, if the number of colors are
% different from the number of groups return an error. for a single group
% just plot it black.
if exist('colors','var')

    if length(temp_names)<size(colors,1)
        if length(temp_names)>1
            %colors = hsv(length(temp_names));
        else
            colors = [0 0 0];
        end

    end

else
    if size(temp_names,1)>1
        colors = hsv(length(temp_names));
    else
        colors = [0 0 0];
    end
end


%separate the groups and inside a for-loop plot the scatter for each and
%the respective line
% Later on implement a way of doing for both cell and numerical arrays
%%
colors_boxplot = colors-0.15;
colors_boxplot(colors_boxplot<0)= 0;
if nargin<4
fig_handle = figure('Renderer','painters');
end
hold on
if iscell(temp_names)
    for a = 1:length(temp_names)

        aux_points = strcmp(x,temp_names{a});
        n_points = [sum(aux_points),1];

        scatter(a*ones(n_points),...
            data(aux_points),50,colors(a,:),'filled',...
            'MarkerEdgeColor','none','MarkerFaceAlpha',0.4,...
            'jitter','on','JitterAmount',0.06)

        boxplot(data(aux_points),a*ones(n_points),'colors',colors_boxplot(a,:),...
            'PlotStyle','compact','positions',a)


%         plot([a-0.3 a+0.3],[median(data(aux_points)) median(data(aux_points))],...
%             'color',colors(a,:),'LineWidth',3)
    end
    xticks([1:length(temp_names)])
    xticklabels(temp_names)
    ylim([min(data)-0.1 max(data)+0.1])
else %in case group names are in numbers
    temp_names_sorted = sort(temp_names);
    for a = 1:length(temp_names_sorted)

        aux_points = x==temp_names_sorted(a);
        n_points = [sum(aux_points),1];

        scatter(temp_names_sorted(a)*ones(n_points),...
            data(aux_points),50,colors(a,:),'filled',...
            'MarkerEdgeColor','none','MarkerFaceAlpha',0.4,...
            'jitter','on','JitterAmount',0.06)

        boxplot(data(aux_points),temp_names_sorted(a)*ones(n_points),'colors',colors_boxplot(a,:),...
            'PlotStyle','compact','positions',temp_names_sorted(a))
%         plot([temp_names(a)-0.3 temp_names(a)+0.3],[median(data(aux_points)) median(data(aux_points))],...
%             'color',colors(a,:),'LineWidth',3)
    end
    xlim([temp_names_sorted(1)-0.5 temp_names_sorted(end)+0.5])
    ylim([min(data)-0.1 max(data)+0.1])
    xticks(temp_names_sorted)
    xticklabels(temp_names_sorted)
end
