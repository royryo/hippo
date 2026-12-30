%%
clear
close all

%%
file = 'ec014.723';

%%
A = load([file '.res.' 'interp.mat'], 'f', 'corrCoef', 'Ws', 'MSE', 'lambdas', 'cellInfo', 'cells');
B = load([file '.res.' 'midSq.mat'], 'f', 'corrCoef', 'Ws', 'MSE', 'lambdas', 'cellInfo', 'cells');

%%
% Increase the window
% Set LFPs at spike times to NaN and run CWT with missing data
% 312.5 Hz
% 1.6 ms
% 1.6 ms + after (hyperpolarization)
% whole curve shift down?

figure
for ii = 1:2
    subplot(1, 2, ii)
    plot(A.f, nanmean(real(A.corrCoef(A.cellInfo.type(A.cells) == ii,:))))
    hold on
    plot(B.f, nanmean(real(B.corrCoef(:,B.cellInfo.type(B.cells) == ii)), 2))
    hold off
    set(gca, 'XScale', 'log', 'XMinorTick', 'off', 'XTick', flip(round(A.f(1:2:end))))
    xlim([A.f(end) A.f(1)])
    xlabel('Hz')
    if ii == 1
        ylabel('\Re(r)')
        title('Pyramidal Cells')
    else
        title('Interneurons')
        legend('Linear Interpolation', 'No Removal')
    end
end
