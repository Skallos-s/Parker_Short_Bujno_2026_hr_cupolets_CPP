% Save directory
bin_rn_direc = "save_direct/bins_1600_rN_16";
full_direc   = bin_rn_direc + "/path_comparisons/";

% Which bin to start from?
bin_start = 0:1599;

% Plot difference or full paths
plot_diff = false;
% Include this in figure name

% String manipulation
if isequal(size(bin_start), [1 1])
    suffix = "_" + num2str(bin_start);
else
    suffix = "s_" + num2str(bin_start(1,1)) + "-" + num2str(bin_start(1,end));
end

% Color gradient
hsvmap   = hsv(numel(bin_start));
alphamap = [ones(numel(bin_start),3) ones(numel(bin_start),1) * 0.4];

% Create new 3D plot
figure(Name="Path_Comparison_Starting_on_Bin" + suffix);

% Loop over values of bin_start
for k = bin_start

    % Read in path data
    bezier_path = readmatrix(full_direc + "bezier_path/bin_" + k + "_bezier.txt");
    system_path = readmatrix(full_direc + "system_path/bin_" + k + "_system.txt");
    differ_path = bezier_path - system_path;
    
    %Plot
    if plot_diff
        plot3(differ_path(:,2), differ_path(:,3), differ_path(:,4), "g.");
        hold on
    else
        plot3(bezier_path(:,2), bezier_path(:,3), bezier_path(:,4), 'Color', hsvmap(k+1,:));
        hold on;
        plot3(system_path(:,2), system_path(:,3), system_path(:,4), 'Color', alphamap(k+1,:));
    end
end
hold off;

xlabel("X");
ylabel("Y");
zlabel("Z");