% Ascending & Descending Aorta Pressure (6, 12, 20 wk)
% Using mean (SD) values from the table image.
weeks = [6 12 20];
% ---------- Data: [6wk, 12wk, 20wk] ----------
% Ascending aorta
AscSys_Sham = [87.75 111.75 101.25]; %Ascending aorta, Systolic pressure sham
AscSysSD_Sham = [18.98 26.94 16.28];

AscSys_CoA  = [94.75 108.00 109.50]; %Ascending aorta, Systolic pressure COA
AscSysSD_CoA = [18.82 11.23 11.00];

AscDia_Sham = [57.75 72.50 76.00]; %Ascending aorta, DIAstolic pressure sham
AscDiaSD_Sham = [10.60 19.77 10.55];

AscDia_CoA  = [57.00 67.25 74.25]; %Ascending aorta, DIAstolic pressure coa
AscDiaSD_CoA = [16.69  8.54  6.13];

% Descending aorta
DescSys_Sham = [83.50 105.00 101.00]; %descending aorta, Systolic pressure sham
DescSysSD_Sham = [16.52 27.35 17.03];

DescSys_CoA  = [71.75 80.75 85.75]; %descending aorta, Systolic pressure COA
DescSysSD_CoA = [10.21  8.30  3.30];

DescDia_Sham = [57.00 70.50 74.50]; %descending aorta, DIAstolic  pressure sham
DescDiaSD_Sham = [11.61 19.94 11.12];

DescDia_CoA  = [47.50 64.50 72.11]; %descending aorta, DIAstolic  pressure coa
DescDiaSD_CoA = [ 7.60  5.80  6.27];

% --- Pressure Gradient ---
Grad_Sham = AscSys_Sham - DescSys_Sham
Grad_CoA  = AscSys_CoA  - DescSys_CoA

% ---------- Plot ----------

figure('Color','w');
tiledlayout(1,2,'Padding','compact','TileSpacing','compact');

% --- Ascending ---
nexttile; hold on; grid on;
errorbar(weeks, AscSys_Sham, AscSysSD_Sham, '-o', 'LineWidth', 1.5, 'MarkerSize', 7);
errorbar(weeks, AscSys_CoA,  AscSysSD_CoA,  '-o', 'LineWidth', 1.5, 'MarkerSize', 7);

errorbar(weeks, AscDia_Sham, AscDiaSD_Sham, '--s', 'LineWidth', 1.5, 'MarkerSize', 7);
errorbar(weeks, AscDia_CoA,  AscDiaSD_CoA,  '--s', 'LineWidth', 1.5, 'MarkerSize', 7);

title('Ascending Aorta Pressure');
xlabel('Weeks'); ylabel('Pressure (mmHg)');
xticks(weeks);
legend({'Sys Sham','Sys CoA','Dia Sham','Dia CoA'}, 'Location','best');

% --- Descending ---
nexttile; hold on; grid on;
errorbar(weeks, DescSys_Sham, DescSysSD_Sham, '-o', 'LineWidth', 1.5, 'MarkerSize', 7);
errorbar(weeks, DescSys_CoA,  DescSysSD_CoA,  '-o', 'LineWidth', 1.5, 'MarkerSize', 7);

errorbar(weeks, DescDia_Sham, DescDiaSD_Sham, '-s', 'LineWidth', 1.5, 'MarkerSize', 7);
errorbar(weeks, DescDia_CoA,  DescDiaSD_CoA,  '--s', 'LineWidth', 1.5, 'MarkerSize', 7);

title('Descending Aorta Pressure');
xlabel('Weeks'); ylabel('Pressure (mmHg)');
xticks(weeks);
legend({'Sys Sham','Sys CoA','Dia Sham','Dia CoA'}, 'Location','best');

