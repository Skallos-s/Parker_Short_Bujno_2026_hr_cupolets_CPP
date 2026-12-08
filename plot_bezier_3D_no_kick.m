% Save directory
bin_rn_direc  = "save_direct/bins_1600_rN_16";
maximum_error = bin_rn_direc + "/path_comparisons";

prefix = maximum_error + "/bezier_path/bin_";
suffix = "_bezier.txt";


% Color gradient
colmap = hsv(1600);

% Surface coordinates initialization
SX = [];
SY = [];
SZ = [];

length = 0; % Used to determine when discrete bezier path shortens
index  = 0; % Index of first bin in strip
skip  = 25; % How often to skip rows

% Colors
hsv_col_map = hsv(1600);  

% Create new 3D plot
figure(Name="Bezier Path Surface (No Kick)");
% Loop over files
for i = 0:1:1599

    % Load error file
    bezier = readmatrix(prefix + i + suffix);

    % Get X/Y/Z
    X = bezier(:,2);
    Y = bezier(:,3);
    Z = bezier(:,4);

    if (numel(X) ~= length && numel(SX) > 0)
        % Reduce surface data
        id_space = 1:skip:size(SX,2)-1;
        id_space(end+1) = size(SX,2);
        
        NSX = SX(:,id_space);
        NSY = SY(:,id_space);
        NSZ = SZ(:,id_space);

        % Plot bezier
        s = surf(NSX, NSY, NSZ);
        s.CData = meshgrid(1:size(NSX,2), 1:size(NSX,1));
        colormap(hsv_col_map(index+id_space,:));
        freezeColors;
        hold on
        
        % Update index
        index = i;
        
        % Surface coordinates truncation
        SX(end,:) = [];
        SY(end,:) = []; % Left truncation
        SZ(end,:) = [];
        SX(:,1:end-1) = [];
        SY(:,1:end-1) = []; % Keep first row
        SZ(:,1:end-1) = [];
    end
    
    % Set new length
    length = numel(X);

    % Concatenate onto coordinates
    SX(1:numel(X),end+1) = X;
    SY(1:numel(Y),end+1) = Y;
    SZ(1:numel(Z),end+1) = Z;
    
end

% Reduce surface data
%id_space = 1:skip:size(SX,2)-1;
%id_space(end+1) = size(SX,2);

%NSX = SX(:,id_space);
%NSY = SY(:,id_space);
%NSZ = SZ(:,id_space);

% Plot bezier
%s = surf(NSX, NSY, NSZ);
%s.CData = meshgrid(1:size(NSX,2), 1:size(NSX,1));

% Plot labels
xlabel("X");
ylabel("Y");
zlabel("Z");