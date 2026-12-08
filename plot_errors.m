% Save directory
bin_rn_direc  = "save_direct/bins_1600_rN_16";
maximum_error = bin_rn_direc + "/path_comparisons";

prefix = maximum_error + "/errors_path/bin_";
suffix = "_errors.txt";


% Color gradient
colmap = hsv(1600/50);

% Surface coordinates initialization
SX = [];
SY = [];
SZ = [];

% Create new 3D plot
figure(Name="Errors of Paths: (Blue is bin 0)");
plot3(0,0,0);
hold on
% Loop over files
for i = 0:50:1599

    % Load error file
    error = readmatrix(prefix + i + suffix);

    % Get X/Y/Z
    X = error(:,2);
    Y = error(:,3);
    Z = error(:,4);

    % Concatenate onto coordinates
    SX(1:numel(X),end+1) = X;
    SY(1:numel(Y),end+1) = Y;
    SZ(1:numel(Z),end+1) = Z;
    
end

% Plot error
s = surf(SX, SY, SZ);
s.CData = meshgrid(0:1/31:1);
xlabel("X");
ylabel("Y");
zlabel("Z");


% Create new 2D plot
figure(Name="Maximum Errors");

% Load maximum errors
error = readmatrix(maximum_error + "/maximum_errors.txt");

% Get maximum error
E = error(:,1);

% Plot maximum error
plot(1:1600, E);


% Create new 2D plot
figure(Name="Standard Deviation of Errors");

% Load maximum errors
error = readmatrix(maximum_error + "/std_errors.txt");

% Get maximum error
E = error(:,1);

% Plot maximum error
plot(1:1600, E);