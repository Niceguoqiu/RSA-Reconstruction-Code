clc
clear;

%% Description
% The function of this code is to reconstruct 3D RSA under square grid scanning scheme: 
% overlaying the results along both the X-axis and Y-axis scanning directions.

%% Read data in.mat format£¨converted from .dzt format£©
folder_path = '/Users/niceguoqiu/Desktop/RSA_reconstruction_code/Square_grid_scanning_scheme';
file_list = dir(fullfile(folder_path,'*.mat'));         
file_length = length(file_list);  

% File sequence:
% 01-22: Scanning along the positive X-axis, with Y ranging from 000 to 360, labeled Y000-Y360;
% 23-44: Scanning along the positive Y-axis, with X ranging from 000 to 360, labeled X000-X360;

%% Parameter Settings
x_max = 3.6;                   % profile length trimming (m)
tt2w_max = 16;                 % two-way traveltime trimming (ns)
gap = 0.45;                    % Root Collar Position Reservation
gap_xy = 22;                   
num_slices_one_side = 11;      
medfiltsize = 5;               
p = 0.7;                       % Image Transparency 0~1
Amplitude_Threshold = 6000;    % Instantaneous amplitude threshold
Stand_k = 12000;               % Standardized range of signal strength
Velosity = 0.1272;             % Radar wave velocity (m/ns)
drift = 0.2048;                % offset
eps = 10;                      % DBSCAN clustering denoising: neighborhood radius
MinPts = 250;                  % DBSCAN clustering denoising: threshold for the number of data objects in the neighborhood

%%Initialization
Bscan_1_Orig = cell(1,file_length);      
x_1_Orig = cell(1,file_length);          
tt2w_1_Orig = cell(1,file_length);
tt2w_2_Remove_drift = cell(1,file_length);
Convert_tt2w_to_depth = cell(1,file_length);
Bscan_2_Filter = cell(1,file_length);    
                                              
Bscan_3_dinst = cell(1,file_length);     
Bscan_4_th1 = cell(1,file_length);       
Bscan_5_norm = cell(1,file_length);      
Bscan_6_stand = cell(1,file_length);     
Bscan_7_th2 = cell(1,file_length);       
Bscan_8_dbcsan = cell(1,file_length);    

%% Step 1: Load data, trim image, display image
x = 0:0.15:0.15*(0.5*file_length-1);  
y = 0:0.15:0.15*(0.5*file_length-1);  
for i=1:file_length
    file_name = file_list(i).name;      
    file_path = fullfile(file_name);    
    data = load(file_path);             
    dx = data.IPD.dx;                   % scan step size
    dt = data.IPD.dt;                   % sampling rate
    [ns,ntr] = size(data.IPD.d);        
    if ns*dt <= tt2w_max && ntr*dx <= x_max
       Bscan_1_Orig{1,i} = data.IPD.d;
       x_1_Orig{1,i} = data.IPD.x;
       tt2w_1_Orig{1,i} = -data.IPD.tt2w;
    elseif ns*dt <= tt2w_max && ntr*dx > x_max
       Bscan_1_Orig{1,i} = data.IPD.d(:,1:round(x_max/dx));
       x_1_Orig{1,i} = data.IPD.x(1,1:round(x_max/dx));
       tt2w_1_Orig{1,i} = -data.IPD.tt2w;
    elseif ns*dt > tt2w_max && ntr*dx <= x_max
       Bscan_1_Orig{1,i} = data.IPD.d(1:round(tt2w_max/dt),:);
       x_1_Orig{1,i} = data.IPD.x;
       tt2w_1_Orig{1,i} = -data.IPD.tt2w(1,1:round(tt2w_max/dt));
    else
       Bscan_1_Orig{1,i} = data.IPD.d(1:round(tt2w_max/dt),1:round(x_max/dx));
       x_1_Orig{1,i} = data.IPD.x(1,1:round(x_max/dx));
       tt2w_1_Orig{1,i} = -data.IPD.tt2w(1,1:round(tt2w_max/dt));
    end
end

%% Step2£ºData preprocessing
for i=1:file_length
    %Step2.1:Remove DC
    [ns,ntr] = size(Bscan_1_Orig{1,i});          
    dc = ones(ns,1)*mean(Bscan_1_Orig{1,i},1);   
    Strength1 =  Bscan_1_Orig{1,i} - dc;         
    %Step2.2:Remove background
    backgr = mean(Bscan_1_Orig{1,i}');         
    Bscan_2_Filter{1,i} = Strength1 - backgr' * ones(1,ntr);  
    %Step2.3:median filter
    Bscan_2_Filter{1,i} = medfilt2(Bscan_2_Filter{1,i},[medfiltsize,medfiltsize]);
    %Step2.4:Remove signal offset
    Bscan_2_Filter{1,i} = Bscan_2_Filter{1,i}(round(drift/Velosity/dt):end,:);
    %Step2.5:Time axis alignment zero point
    tt2w_2_Remove_drift{1,i} = 0:-dt:-round((tt2w_max-drift/Velosity)/dt)*dt;
    %Step2.6:Time-depth conversion
    Convert_tt2w_to_depth{1,i} = Velosity * tt2w_2_Remove_drift{1,i} / 2;
end

%% Step3: Instantaneous amplitude attribute analysis
for i = 1:file_length
   [ns,ntr] = size(Bscan_2_Filter{1,i});
   Bscan_3_dinst{1,i} = zeros(ns,ntr);           
   ns3  = 3 * ns;
   for j = 1:ntr
       tr = Bscan_2_Filter{1,i}(:,j);
       % Hilbert transform %%%%%%%%%%%%%%%%%%%%%%%
       ftr = fft(tr,ns3);
       h  = zeros(ns3,1);
       if ns3 >0 && 2*fix(ns3/2)==ns3   
           h([1 ns3/2+1]) = 1;
           h(2:ns3/2) = 2;
       elseif ns3 > 0                  
           h(1) = 1;
           h(2:(ns3+1)/2) = 2;
       end
       ht = ifft(ftr.*h);
   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%    
       ht = ht(1:ns,1);
  % instantaneous amplitude (envelope)
       Bscan_3_dinst{1,i}(:,j) = abs(ht);
   end
end

%% Step4: Amplitude standardization: [0 12000]
for i=1:file_length
    [~,n] = size(Bscan_3_dinst{1,i});
    dinst_max = max(max(Bscan_3_dinst{1,i}));
    dinst_min = min(min(Bscan_3_dinst{1,i}));
    for j =1:n
        tem = Bscan_3_dinst{1,i}(:,j);
        Bscan_5_norm{1,i}(:,j) = (tem - dinst_min)/(dinst_max - dinst_min);  
    end
    Bscan_6_stand{1,i} = Stand_k *  Bscan_5_norm{1,i};   
end

%Display instantaneous amplitude c-scan
figure(1)
hold on;grid on;box on;
for i=1:file_length
    if i <= gap_xy
        [X_axis,Z_axis] = meshgrid(x_1_Orig{1,i},Convert_tt2w_to_depth{1,i});
        if i <= num_slices_one_side 
            Y_axis = y(i)*ones(size(X_axis));
            slice = surf(X_axis,Y_axis,Z_axis,Bscan_6_stand{1,i}); 
        else
            Y_axis = y(i)*ones(size(X_axis))+gap;
            slice = surf(X_axis,Y_axis,Z_axis,Bscan_6_stand{1,i}); 
        end
    else
        [Y_axis,Z_axis] = meshgrid(x_1_Orig{1,i},Convert_tt2w_to_depth{1,i});
        if i <= 3*num_slices_one_side 
            X_axis = x(i-gap_xy)*ones(size(Y_axis));
            slice = surf(X_axis,Y_axis,Z_axis,Bscan_6_stand{1,i}); 
        else
            X_axis = x(i-gap_xy)*ones(size(Y_axis))+gap;
            slice = surf(X_axis,Y_axis,Z_axis,Bscan_6_stand{1,i}); 
        end
    end
    shading interp 
    set(slice,'facealpha',p);
end
xlabel('X (m)');xlim([0 3.6]);set(gca,'XTick',(0:0.6:3.6));
ylabel('Y (m)');ylim([0 3.6]);set(gca,'YTick',(0:0.6:3.6));
zlabel('Z (m)');zlim([-0.9 0]);set(gca,'ZTick',(-0.9:0.3:0));
xticklabels({'0','0.6','1.2','1.8','2.4','3.0','3.6'});
yticklabels({'0','0.6','1.2','1.8','2.4','3.0','3.6'});
zticklabels({'0.9','0.6','0.3','0'});
set(gca,'XTickLabelRotation',0);
set(gca,'YTickLabelRotation',0);
set(gca,'FontSize',16);
set(gca,'FontWeight','bold');
set(gca,'FontName','Times New Roman');
colormap(jet);colorbar;
view(-45,70);
set(gcf,'unit','normalized','position',[0.1 0.1 0.55 0.55]);

%% Step5: threshold segmentation
num_area = zeros(1,file_length);       
x_centroid = zeros(1,file_length);
z_centroid = zeros(1,file_length);

for i=1:file_length
    Strength =  Bscan_6_stand{1,i};              
    [ns,ntr] = size(Strength);
    for j = 1:ntr           
        for k =1:ns        
            Amplitude = Strength(k,j);
            if  Amplitude - Amplitude_Threshold<= 0
                Bscan_7_th2{1,i}(k,j) = 0;         
                z{1,i}(k,j) = 0;
            else
                Bscan_7_th2{1,i}(k,j) = Amplitude;   
                z{1,i}(k,j) = 1;
                num_area(1,i) = num_area(1,i) + 1;
            end
        end
    end
end

%Display threshold segmentation results
figure(2)
hold on;grid on;box on;
for i=1:file_length
    if i <= gap_xy
        [X_axis,Z_axis] = meshgrid(x_1_Orig{1,i},Convert_tt2w_to_depth{1,i});
        if i <= num_slices_one_side 
            Y_axis = y(i)*ones(size(X_axis));
            slice = surf(X_axis,Y_axis,Z_axis,Bscan_7_th2{1,i}); 
        else
            Y_axis = y(i)*ones(size(X_axis))+gap;
            slice = surf(X_axis,Y_axis,Z_axis,Bscan_7_th2{1,i}); 
        end
    else
        [Y_axis,Z_axis] = meshgrid(x_1_Orig{1,i},Convert_tt2w_to_depth{1,i});
        if i <= 3*num_slices_one_side 
            X_axis = x(i-gap_xy)*ones(size(Y_axis));
            slice = surf(X_axis,Y_axis,Z_axis,Bscan_7_th2{1,i}); 
        else
            X_axis = x(i-gap_xy)*ones(size(Y_axis))+gap;
            slice = surf(X_axis,Y_axis,Z_axis,Bscan_7_th2{1,i}); 
        end
    end
 
    shading interp 
    set(slice,'facealpha',p);
end
xlabel('X (m)');xlim([0 3.6]);set(gca,'XTick',(0:0.6:3.6));
ylabel('Y (m)');ylim([0 3.6]);set(gca,'YTick',(0:0.6:3.6));
zlabel('Z (m)');zlim([-0.9 0]);set(gca,'ZTick',(-0.9:0.3:0));
xticklabels({'0','0.6','1.2','1.8','2.4','3.0','3.6'});
yticklabels({'0','0.6','1.2','1.8','2.4','3.0','3.6'});
zticklabels({'0.9','0.6','0.3','0'});
set(gca,'XTickLabelRotation',0);
set(gca,'YTickLabelRotation',0);
set(gca,'FontSize',16);
set(gca,'FontWeight','bold');
set(gca,'FontName','Times New Roman');
colormap(jet);colorbar;
view(-45,70);
set(gcf,'unit','normalized','position',[0.1 0.1 0.55 0.55]);

%% Step6£ºDBSCAN clustering denoising
for i=1:file_length
    [row,col] = find(z{1,i} == 1);                
    location{1,i} = [row,col];                    
    %scatter(location{1,i}(:,1),location{1,i}(:,2));
    idx{1,i} = dbscan(location{1,i},eps,MinPts);          % Reverse clustering marker, -1 represents noise
    %gscatter(location{1,i}(:,1),location{1,i}(:,2),idx);
    [m,~] = size(idx{1,i});
    for j = 1:m
        if idx{1,i}(j,1) == -1
            z{1,i}(location{1,i}(j,1),location{1,i}(j,2)) = 0;
        end
    end
    Bscan_8_dbcsan{1,i} = Bscan_7_th2{1,i} .* z{1,i};
end

%Show the denoising effect of DBSCAN clustering
figure(3)
hold on;grid on;box on;
for i=1:file_length
    if i <= gap_xy
        [X_axis,Z_axis] = meshgrid(x_1_Orig{1,i},Convert_tt2w_to_depth{1,i});
        if i <= num_slices_one_side 
            Y_axis = y(i)*ones(size(X_axis));
            slice = surf(X_axis,Y_axis,Z_axis,Bscan_8_dbcsan{1,i}); 
        else
            Y_axis = y(i)*ones(size(X_axis))+gap;
            slice = surf(X_axis,Y_axis,Z_axis,Bscan_8_dbcsan{1,i}); 
        end
    else
        [Y_axis,Z_axis] = meshgrid(x_1_Orig{1,i},Convert_tt2w_to_depth{1,i});
        if i <= 3*num_slices_one_side 
            X_axis = x(i-gap_xy)*ones(size(Y_axis));
            slice = surf(X_axis,Y_axis,Z_axis,Bscan_8_dbcsan{1,i}); 
        else
            X_axis = x(i-gap_xy)*ones(size(Y_axis))+gap;
            slice = surf(X_axis,Y_axis,Z_axis,Bscan_8_dbcsan{1,i}); 
        end
    end
    
    shading interp 
    set(slice,'facealpha',p);
end
xlabel('X (m)');xlim([0 3.6]);set(gca,'XTick',(0:0.6:3.6));
ylabel('Y (m)');ylim([0 3.6]);set(gca,'YTick',(0:0.6:3.6));
zlabel('Z (m)');zlim([-0.9 0]);set(gca,'ZTick',(-0.9:0.3:0));
xticklabels({'0','0.6','1.2','1.8','2.4','3.0','3.6'});
yticklabels({'0','0.6','1.2','1.8','2.4','3.0','3.6'});
zticklabels({'0.9','0.6','0.3','0'});
set(gca,'XTickLabelRotation',0);
set(gca,'YTickLabelRotation',0);
set(gca,'FontSize',16);
set(gca,'FontWeight','bold');
set(gca,'FontName','Times New Roman');
colormap(jet);colorbar;
view(-45,70);
set(gcf,'unit','normalized','position',[0.1 0.1 0.55 0.55]);

%% Step7: 3D interpolation, drawing isosurfaces, and reconstructing RSA

AlongX_x = x_1_Orig{1,1};
AlongX_y = [0:0.15:1.5,2.1:0.15:3.6];
AlongX_z = Convert_tt2w_to_depth{1,1};
[AlongX_X,AlongX_Y,AlongX_Z] = meshgrid(AlongX_x,AlongX_z,AlongX_y);     
AlongX_bscan =  Bscan_8_dbcsan(1,1:22);
AlongX_Bscan = cat(3,AlongX_bscan{:});

[AlongX_cha_X,AlongX_cha_Y,AlongX_cha_Z] = meshgrid(AlongX_x,AlongX_z,0:0.01:3.6);
AlongX_V = interp3(AlongX_X,AlongX_Y,AlongX_Z,AlongX_Bscan,AlongX_cha_X,AlongX_cha_Y,AlongX_cha_Z,'spline');

AlongY_x = [0:0.15:1.5,2.1:0.15:3.6];
AlongY_y = x_1_Orig{1,1};
AlongY_z = Convert_tt2w_to_depth{1,1};
[AlongY_X,AlongY_Y,AlongY_Z] = meshgrid(AlongY_y,AlongY_z,AlongY_x);     
AlongY_bscan =  Bscan_8_dbcsan(1,23:44);
AlongY_Bscan = cat(3,AlongY_bscan{:});

[AlongY_cha_X,AlongY_cha_Y,AlongY_cha_Z] = meshgrid(AlongY_y,AlongY_z,0:0.01:3.6);
AlongY_V = interp3(AlongY_X,AlongY_Y,AlongY_Z,AlongY_Bscan,AlongY_cha_X,AlongY_cha_Y,AlongY_cha_Z,'spline');

%7.5£ºReconstruct RSA by scanning data along the x-axis direction
figure(4)
hold on;grid on;box on
p = patch(isosurface(AlongX_cha_X,AlongX_cha_Z,AlongX_cha_Y,AlongX_V,Amplitude_Threshold));
p.FaceColor = [0.59 0.97 0.02];
p.EdgeColor = 'none';
p.FaceAlpha = 1;

%7.6£ºReconstruct RSA by scanning data along the y-axis direction
p = patch(isosurface(AlongY_cha_Z,AlongY_cha_X,AlongY_cha_Y,AlongY_V,Amplitude_Threshold));
p.FaceColor = [0.59 0.97 0.02];
p.EdgeColor = 'none';
p.FaceAlpha = 1;
daspect([1 1 1])
view(3); 
axis tight
camlight 
lighting gouraud

xlabel('X (m)');xlim([0 3.6]);set(gca,'XTick',(0:0.6:3.6));
ylabel('Y (m)');ylim([0 3.6]);set(gca,'YTick',(0:0.6:3.6));
zlabel('Z (m)');zlim([-0.9 0]);set(gca,'ZTick',(-0.9:0.3:0));
xticklabels({'0','0.6','1.2','1.8','2.4','3.0','3.6'});
yticklabels({'0','0.6','1.2','1.8','2.4','3.0','3.6'});
zticklabels({'0.9','0.6','0.3','0'});
set(gca,'XTickLabelRotation',0);
set(gca,'YTickLabelRotation',0);
set(gca,'FontSize',16);
set(gca,'FontWeight','bold');
set(gca,'FontName','Times New Roman');
view(-45,70);
set(gcf,'unit','normalized','position',[0.1 0.1 0.55 0.55]);