clc
clear;

%% Description
% The function of this code is to reconstruct 3D RSA under concentric_circular scanning scheme: 
folder_path = '/Users/niceguoqiu/Desktop/RSA_reconstruction_code/Concentric_circular_scanning_scheme';
file_list = dir(fullfile(folder_path,'*.mat'));         
file_length = length(file_list);  

% File sequence:
% R030-R180: Scanning Radius: r = 30:15:180 (cm)

%% Parameter Settings
R = 0.3:0.15:1.8;              
p = 0.7;                       
medfiltsize = 5;               
Amplitude_Threshold = 6000;  
Iso_Threshold = 6000;
Stand_k = 12000;               
Velosity = 0.1272;             
drift = 0.2048;
eps = 10;                      
MinPts = 150;                 

%%Initialization
Bscan_1_Orig = cell(1,file_length);      
x_1_Orig = cell(1,file_length);         
tt2w_1_Orig = cell(1,file_length);
tt2w_2_Remove_drift = cell(1,file_length);
Convert_tt2w_to_depth = cell(1,file_length);                                        
Bscan_2_Crop = cell(1,file_length); 
Bscan_3_Filter = cell(1,file_length);   
Bscan_4_dinst = cell(1,file_length);           
Bscan_5_norm = cell(1,file_length);      
Bscan_6_stand = cell(1,file_length);     
Bscan_7_th2 = cell(1,file_length);      
Bscan_8_dbcsan = cell(1,file_length);  

%% Step1£ºLoad data, trim image, display image
y = 0:0.15:0.15*(file_length-1);  

for i=1:file_length
    file_name = file_list(i).name;        
    file_path = fullfile(file_name);      
    data = load(file_path);               
    Bscan_1_Orig{1,i} = data.IPD.d;       
    x_1_Orig{1,i} = data.IPD.x;           
    tt2w_1_Orig{1,i} = -data.IPD.tt2w; 
    dx = x_1_Orig{1,1}(1,2);
    dt = -tt2w_1_Orig{1,1}(1,2);
    C_ntr = round(2*pi*R/dx);
    
    %Trim to standard circumference length
    [ns,ntr] = size(Bscan_1_Orig{1,i});    
    if ntr >= C_ntr(1,i)
        Bscan_2_Crop{1,i} = Bscan_1_Orig{1,i}(:,1:C_ntr(1,i));
    else
        sup = zeros(ns,C_ntr(1,i)-ntr);
        Bscan_2_Crop{1,i} = [Bscan_1_Orig{1,i} sup];
    end
    
end

%% Step2£ºData preprocessing
for i=1:file_length
    %Step2.1:Remove DC
    [ns,ntr] = size(Bscan_2_Crop{1,i});          
    dc = ones(ns,1)*mean(Bscan_2_Crop{1,i},1);   
    Strength1 =  Bscan_2_Crop{1,i} - dc;         
    %Step2.2:Remove background
    backgr = mean(Bscan_2_Crop{1,i}');        
    Bscan_3_Filter{1,i} = Strength1 - backgr' * ones(1,ntr);  
    %Step2.3:median filter
    Bscan_3_Filter{1,i} = medfilt2(Bscan_3_Filter{1,i},[medfiltsize,medfiltsize]);
    %Step2.4:Remove signal offset
    Bscan_3_Filter{1,i} = Bscan_3_Filter{1,i}(round(drift/Velosity/dt):end-1,:);
    %Step2.5:Remove Outliers
    Bscan_3_Filter1{1,i} = filloutliers(Bscan_3_Filter{1,i},'nearest',1);
    %Step2.6:Time axis alignment zero point
    tt2w_2_Remove_drift{1,i} = 0:-dt:-round((-min(tt2w_1_Orig{1,i})-drift/Velosity)/dt)*dt;
    %Step2.7:Time-depth conversion
    Convert_tt2w_to_depth{1,i} = Velosity * tt2w_2_Remove_drift{1,i} / 2;
end

%Display the results of data preprocessing
figure(1)
hold on;box on;grid on;
for i=1:file_length
    [ns,ntr] = size(Bscan_3_Filter1{1,i});
    theta = linspace(0,2*pi,ntr);
    [Z_axis,T] = meshgrid(Convert_tt2w_to_depth{1,i}, theta);
    X_axis = R(i) * cos(T-pi); 
    Y_axis = R(i) * sin(T-pi); 
    slice = surf(X_axis',Y_axis',Z_axis',Bscan_3_Filter1{1,i});
    set(slice,'facealpha',p);
    shading interp 
end

xlabel('X (m)');xlim([-1.8 1.8]);set(gca,'XTick',(-1.8:0.3:1.8));
ylabel('Y (m)');ylim([-1.8 1.8]);set(gca,'YTick',(-1.8:0.3:1.8));
zlabel('Depth (m)');zlim([-0.9 0]);set(gca,'ZTick',(-0.9:0.3:0));
xticklabels({'0','0.6','1.2','1.8','2.4','3.0','3.6'});
yticklabels({'0','0.6','1.2','1.8','2.4','3.0','3.6'});
zticklabels({'0.9','0.6','0.3','0'});
set(gca,'XTickLabelRotation',0);
set(gca,'YTickLabelRotation',0);
set(gca,'FontSize',16);
set(gca,'FontWeight','bold');
set(gca,'FontName','Times New Roman');
colormap(gray);colorbar;
set(gcf,'unit','normalized','position',[0.1 0.1 0.55 0.55]);
view(-45,70);

%% Step3: Instantaneous amplitude attribute analysis
for i = 1:file_length
   [ns,ntr] = size(Bscan_3_Filter1{1,i});
   Bscan_4_dinst{1,i} = zeros(ns,ntr);          
   ns3  = 3 * ns;
   for j = 1:ntr
       tr = Bscan_3_Filter1{1,i}(:,j);
       % Hilbert transform %%%%%%%%%%%%%%%%%%%%%%%
       ftr = fft(tr,ns3);
       h  = zeros(ns3,1);
       if ns3 >0 && 2*fix(ns3/2)==ns3   % even
           h([1 ns3/2+1]) = 1;
           h(2:ns3/2) = 2;
       elseif ns3 > 0                 % odd 
           h(1) = 1;
           h(2:(ns3+1)/2) = 2;
       end
       ht = ifft(ftr.*h);
   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%    
       ht = ht(1:ns,1);
  % instantaneous amplitude (envelope)
       Bscan_4_dinst{1,i}(:,j) = abs(ht);
   end
end

%% Step4: Amplitude standardization: [0 12000]
for i=1:file_length
    [~,n] = size(Bscan_4_dinst{1,i});
    dinst_max = max(max(Bscan_4_dinst{1,i}));
    dinst_min = min(min(Bscan_4_dinst{1,i}));
    for j =1:n
        tem = Bscan_4_dinst{1,i}(:,j);
        Bscan_5_norm{1,i}(:,j) = (tem - dinst_min)/(dinst_max - dinst_min);  
    end
    Bscan_6_stand{1,i} = Stand_k *  Bscan_5_norm{1,i};   
end

%Display instantaneous amplitude c-scan
figure(2)
hold on;box on;grid on;
for i=1:file_length
    [ns,ntr] = size(Bscan_6_stand{1,i});
    theta = linspace(0,2*pi,ntr);
    [Z_axis,T] = meshgrid(Convert_tt2w_to_depth{1,i},theta);
    X_axis = R(i) * cos(T-pi); 
    Y_axis = R(i) * sin(T-pi); 
    slice = surf(X_axis',Y_axis',Z_axis',Bscan_6_stand{1,i});
    set(slice,'facealpha',p);
    shading interp 
end

xlabel('X (m)');xlim([-1.8 1.8]);set(gca,'XTick',(-1.8:0.3:1.8));
ylabel('Y (m)');ylim([-1.8 1.8]);set(gca,'YTick',(-1.8:0.3:1.8));
zlabel('Depth (m)');zlim([-0.9 0]);set(gca,'ZTick',(-0.9:0.3:0));
xticklabels({'0','0.6','1.2','1.8','2.4','3.0','3.6'});
yticklabels({'0','0.6','1.2','1.8','2.4','3.0','3.6'});
zticklabels({'0.9','0.6','0.3','0'});
set(gca,'XTickLabelRotation',0);
set(gca,'YTickLabelRotation',0);
set(gca,'FontSize',16);
set(gca,'FontWeight','bold');
set(gca,'FontName','Times New Roman');
colormap(jet);colorbar;
set(gcf,'unit','normalized','position',[0.1 0.1 0.55 0.55]);
view(-45,70);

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

%% Step6: DBSCAN clustering denoising
for i=1:file_length
    [row,col] = find(z{1,i} == 1);                
    location{1,i} = [row,col];                      
    idx{1,i} = dbscan(location{1,i},eps,250);  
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
hold on;box on;grid on;
for i=1:file_length
    [ns,ntr] = size(Bscan_8_dbcsan{1,i});
    theta = linspace(0,2*pi,ntr);
    [Z_axis,T] = meshgrid(Convert_tt2w_to_depth{1,i},theta);
    X_axis = R(i) * cos(T-pi); 
    Y_axis = R(i) * sin(T-pi); 
    slice = surf(X_axis',Y_axis',Z_axis',Bscan_8_dbcsan{1,i});
    set(slice,'facealpha',p);
    shading interp 
end

xlabel('X (m)');xlim([-1.8 1.8]);set(gca,'XTick',(-1.8:0.3:1.8));
ylabel('Y (m)');ylim([-1.8 1.8]);set(gca,'YTick',(-1.8:0.3:1.8));
zlabel('Depth (m)');zlim([-0.9 0]);set(gca,'ZTick',(-0.9:0.3:0));
xticklabels({'0','0.6','1.2','1.8','2.4','3.0','3.6'});
yticklabels({'0','0.6','1.2','1.8','2.4','3.0','3.6'});
zticklabels({'0.9','0.6','0.3','0'});
set(gca,'XTickLabelRotation',0);
set(gca,'YTickLabelRotation',0);
set(gca,'FontSize',16);
set(gca,'FontWeight','bold');
set(gca,'FontName','Times New Roman');
colormap(jet);colorbar;
set(gcf,'unit','normalized','position',[0.1 0.1 0.55 0.55]);
view(-45,70);

%% Step7: 3D interpolation, drawing isosurfaces, and reconstructing RSA
XX_axis = [];YY_axis = [];ZZ_axis = [];bscan = [];

for i=1:file_length           
    [ns,ntr] = size(Bscan_6_stand{1,i});
    theta = linspace(0,2*pi,ntr);
    [Z_axis,T] = meshgrid(Convert_tt2w_to_depth{1,i}, theta);
    X_axis = R(i) * cos(T-pi); 
    Y_axis = R(i) * sin(T-pi); 
    
    XX_axis = [XX_axis,X_axis'];
    YY_axis = [YY_axis,Y_axis'];
    ZZ_axis = [ZZ_axis,Z_axis'];
    bscan = [bscan,Bscan_6_stand{1,i}];
    %bscan = [bscan,Bscan_8_dbcsan{1,i}];
end

XX_axis = reshape(XX_axis,[],1);
YY_axis = reshape(YY_axis,[],1);
ZZ_axis = reshape(ZZ_axis,[],1);
BSCAN = reshape(bscan,[],1);
 

[Xq,Yq,Zq] = meshgrid(-1.8:dx:1.8,-1.8:dx:1.8,Convert_tt2w_to_depth{1,i});

F = scatteredInterpolant(ZZ_axis,XX_axis,YY_axis,BSCAN,'linear','none');
Vq = F(Zq,Xq,Yq);

%Reconstruct RSA
[f, v_vertices] = isosurface(Xq,Yq,Zq,Vq,Iso_Threshold);
figure(4)
s = patch('Faces', f, 'Vertices', v_vertices);
s.FaceColor = [0.59 0.97 0.02];
s.EdgeColor = 'none';
s.FaceAlpha = 1;
view(3);
daspect([1 1 1]);
axis equal;
lighting gouraud;
camlight('headlight');
hold on;box on;grid on;
colormap(jet);

xlabel('X (m)');xlim([-1.8 1.8]);set(gca,'XTick',(-1.8:0.6:1.8));
ylabel('Y (m)');ylim([-1.8 1.8]);set(gca,'YTick',(-1.8:0.6:1.8));
zlabel('Depth (m)');zlim([-0.9 0]);set(gca,'ZTick',(-0.9:0.3:0));
xticklabels({'0','0.6','1.2','1.8','2.4','3.0','3.6'});
yticklabels({'0','0.6','1.2','1.8','2.4','3.0','3.6'});
zticklabels({'0.9','0.6','0.3','0'});
set(gca,'XTickLabelRotation',0);
set(gca,'YTickLabelRotation',0);
set(gca,'FontSize',16);
set(gca,'FontWeight','bold');
set(gca,'FontName','Times New Roman');
colormap(jet);
set(gcf,'unit','normalized','position',[0.1 0.1 0.55 0.55]);
view(-45,70);
