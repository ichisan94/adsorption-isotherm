% Edit this file for each experiment, then run:
%   results = run_adsorption_modeling;

root_dir = fileparts(mfilename('fullpath'));
data_file = fullfile(root_dir, 'data', 'AdsorptionData.xlsx');
output_dir = fullfile(root_dir, 'outputs');

% Experimental metadata used by temperature- and potential-dependent models.
temperature_K = 303.15;
solubility_mg_L = 1000;

% Thirty distinct named models identified in Ahmed (2025).
models = {'Henry','Hill-DeBoer','Langmuir','Freundlich', ...
 'Langmuir-Freundlich-Hybrid','BET','Fowler-Guggenheim','Temkin', ...
 'Kiselev','Flory-Huggins','Dubinin-Radushkevich','Harkins-Jura', ...
 'Hill','Halsey','Jovanovic','Elovich','Toth','Sips', ...
 'Redlich-Peterson','Koble-Carrigan','Radke-Prausnitz','Khan', ...
 'Jossens','Modified-Langmuir-Freundlich','Weber-Van-Vliet', ...
 'Marczewski-Jaroniec','Fritz-Schlunder-4','Polanyi-Potential', ...
 'Baudu','Fritz-Schlunder-5'};

random_seed = 2026;
multistart_runs = 30;
figure_format = 'png';  % png, tif, or pdf
figure_dpi = 600;
show_all_models = true;
best_line_width = 3.0;
other_line_width = 1.4;
