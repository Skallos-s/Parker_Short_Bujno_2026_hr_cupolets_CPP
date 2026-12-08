% Save directory
bin_rn_direc = "save_direct/bins_1600_rN_16";

% Directory to impulse files
prefix = bin_rn_direc + "/path_comparisons/bezier_kick/bin_";

% PS1 Macro controls
macro = readmatrix(bin_rn_direc + "/macrocontrol/ps1_macrocontrol.txt");

% Suffix for files
suffix     = "_bezier_kick.txt";

% Color gradient
colmap = hsv(1600);

% Flags
PLOT_HR_SYSTEM = false;
APPLY_MACRO    = true;

% Create new 3D plot
figure(Name="Bezier Paths (With Kick)");
xlabel("X");
ylabel("Y");
zlabel("Z");

% Plot full HR system
if PLOT_HR_SYSTEM
    HR = readmatrix(bin_rn_direc + "/HR_dynamics.txt");

    % Get x/y/z
    X = HR(:,2);
    Y = HR(:,3);
    Z = HR(:,4);

    plot3(X, Y, Z, 'Color', [0.3 0.3 0.3 0.3]);
    hold on
end

% Loop over files
for i = 0:Cx:1599
    % Load impulse file
    BEZIER = readmatrix(prefix + i + suffix);
    
    % Get x/y/z
    X = BEZIER(:,2);
    Y = BEZIER(:,3);
    Z = BEZIER(:,4);
    
    j = i*(1-APPLY_MACRO) + macro(i+1)*APPLY_MACRO;
        
    plot3(X, Y, Z, 'Color', colmap(j+1,:));
    hold on
end


hold off