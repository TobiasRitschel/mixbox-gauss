%% Test mixture approximations for nonlinear transformations
% Clear command window
clc;

% Clear all variables
clear all;

% Close figures
close all;

% Remove added paths
restoredefaultpath;

% Restore default settings
reset(groot);

%% Add paths
% Add path to source code
addpath(genpath(fullfile(pwd, '../src')));

%% Formatting
% Save figures?
SaveFigures = false;

% Format of figures
Format = 'eps';

% Font size
fs = 16;

% Line width
lw = 3;

% Marker size
ms = 20;

% Face alpha
fa = 0.9;

% Get default figure position
defaultFigurePosition = get(groot, 'DefaultFigurePosition');

% Set default font size
set(groot, 'DefaultAxesFontSize',   fs);

% Set default line widths
set(groot, 'DefaultLineLineWidth',  lw);
set(groot, 'DefaultStairLineWidth', lw);
set(groot, 'DefaultStemLineWidth',  lw);

% Set default interpreter
set(groot, 'DefaultTextInterpreter',                'Latex');
set(groot, 'DefaultColorbarTickLabelInterpreter',   'Latex');
set(groot, 'DefaultAxesTickLabelInterpreter',       'Latex');
set(groot, 'DefaultLegendInterpreter',              'Latex');

% Set default renderer (otherwise, eps figures can become pixelated in Latex)
set(groot, 'DefaultFigureRenderer', 'Painters');

% Set default units
set(groot, 'DefaultFigureUnits', 'Inches');

% Set default figure size and position
set(groot, 'DefaultFigurePosition', get(groot, 'DefaultFigurePosition'));

%% Kernel
% Parameters
t0    = 3;   % Location
gamma = 0.1; % Scale

% Kernel
alpha = @(t) 1./(pi*gamma*(1 + ((t - t0)/gamma).^2));
beta  = @(t) atan((t - t0)/gamma)/pi + 0.5;

%% Identify dominant domain
% Tolerance for main support
epsilon  = 1e-2;

% Identify domain using bisection
[t0, tf] = identify_domain(beta, epsilon);

% Evaluate solution
fprintf('\nBisection\n');
fprintf('---------\n');
fprintf('        beta(%7.3f)  = %12g,    epsilon = %12g\n', t0,         beta(t0),      epsilon );
fprintf('ln (    beta(%7.3f)) = %12g, ln epsilon = %12g\n', t0, log(    beta(t0)), log(epsilon));
fprintf('    1 - beta(%7.3f)  = %12g,    epsilon = %12g\n', tf,     1 - beta(tf),      epsilon );
fprintf('ln (1 - beta(%7.3f)) = %12g, ln epsilon = %12g\n', tf, log(1 - beta(tf)), log(epsilon));

%% Approximation with fmincon
% Order
M = 5;

% Number of measurements
N = 1e2;

% Measurement points
tmeas = linspace(t0, tf, N+1);

% Identify kernel
[chat, muhat, sigmahat, obj, exitflag, output] = identify_kernel(tmeas, M, alpha);

% Collect kernel parameters
thetahat = [muhat; sigmahat];

%% Visualize kernel
% Times
tkern = linspace(t0, tf, 1e3);

% Estimated kernel
[alphahat, alphahat_subkernels] = evaluate_kernel(tkern, chat, thetahat);

% Axis tick labels for bar chart of estimated variables
XTickLabels = cell(1, M+1);

for l = 1:M+1
    XTickLabels{l} = "$c_{" + num2str(l-1) + "}$";
end

%% True kernel
% Select subplot
subplot(221);

% Visualize kernel
plot(tkern, alpha(tkern), 'DisplayName', 'True', 'Color', [0, 0.4470, 0.7410]);

% Axis limits
xlim(tkern([1, end]));

% Title
title('True density');

% Axis handle
h = gca;

% Change font size
h.FontSize = fs;

%% Approximate kernel
% Select subplot
subplot(223);

% Visualize kernel
plot(tkern, alphahat, 'DisplayName', ['Estimated (M = ', num2str(M), ')']);

% Axis limits
xlim(tkern([1, end]));

% Title
title('Approximate density');

% Axis handle
h = gca;

% Change font size
h.FontSize = fs;

%% Subkernels
% Select subplot
subplot(222);

% Visualize kernel
plot(tkern, alphahat_subkernels, 'DisplayName', ['Estimated (M = ', num2str(M), ')']);

% Axis limits
xlim(tkern([1, end]));

% Title
title('Basis functions');

% Axis handle
h = gca;

% Change font size
h.FontSize = fs;

%% Coefficients
% Number of basis functions
n = numel(chat);

% Select figure
figure(1);

% Select subplot
subplot(224);

% Dummy plot to keep box
bar(NaN);

% Set color index
set(gca, 'ColorOrderIndex', 2);

% Add more plots
hold on;

% Visualize true parameter estimates
b = histogram('BinEdges', (0:n)+0.5, 'BinCounts', chat, 'FaceAlpha', fa);

% Stop adding plots
hold off;

% Title
title('Coefficients');

% Axis limits
xlim([-0.75, M+2.75]);

% Axis ticks
xticks(1:10:M+1);

% Axis tick labels
xticklabels(XTickLabels(1:10:M+1));

% Remove bar edges
for i = 1:numel(b), b(i).EdgeColor = 'none'; end

% Remove tick lines
h = gca;
h.XAxis.TickLength = [0, 0];

% Axis handle
h = gca;

% Change font size
h.FontSize = fs;

% Save plot
SavePlot('gauss_mixture_approximation_overview', SaveFigures, Format);

%% Error
% Increase default figure position
set(groot, 'DefaultFigurePosition', defaultFigurePosition.*[1, 1, 0.8, 0.6]);

% Create figure
figure(2);

% Visualize kernel
semilogy(tkern, abs(alpha(tkern) - alphahat), 'DisplayName', 'True', 'Color', [0, 0.4470, 0.7410]);

% Axis limits
xlim(tkern([1, end]));

% Title
title('Approximation error');

% Axis handle
h = gca;

% Change font size
h.FontSize = fs;

% Save plot
SavePlot('gauss_mixture_approximation_error', SaveFigures, Format);