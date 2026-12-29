function plot_optional_rendezvous(out,t,X0,H,G,days,dvH,dvG,corrected,sweep)
% Plot both designs in the same target-centred LVLH convention as Part 2.
blue = [0.00 0.36 0.71]; red = [0.82 0.20 0.06];
td = t/86400;
labels = {'HCW','Generalized'};
fig = figure('Name','Optional 1: trajectories','Color','w','Position',[60 60 1080 465]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile; hold on; grid on; box on;
plot(H.X(:,1),H.X(:,3),'-','Color',blue,'LineWidth',2);
plot(G.X(:,1),G.X(:,3),'--','Color',red,'LineWidth',2);
plot(X0(1),X0(3),'ko','MarkerFaceColor','k');
plot(0,0,'kp','MarkerSize',13,'MarkerFaceColor',[1 0.72 0]);
set(gca,'YDir','reverse'); ylim([X0(3)-1 1]); xlim padded;
xlabel('x, V-bar [km]'); ylabel('z, R-bar [km]');
title('Two linear rendezvous trajectories');
legend([labels {'Departure','Target A'}],'Location','best');
nexttile; hold on; grid on; box on;
plot(td,1e3*(G.X(:,1)-H.X(:,1)),'-','Color',blue,'LineWidth',2);
plot(td,1e3*(G.X(:,3)-H.X(:,3)),'--','Color',red,'LineWidth',2);
xlim([0 td(end)]); xlabel('Time [days]'); ylabel('Difference [m]');
title('Generalized minus HCW'); legend({'x','z'},'Location','best');
exportgraphics(fig,fullfile(out,'Optional_P2_trajectories.png'),'Resolution',300);

fig = figure('Name','Optional 1: state histories','Color','w','Position',[80 50 1080 780]);
tiledlayout(3,2,'TileSpacing','compact','Padding','compact');
names = {'x','y','z'};
for i = 1:3
    nexttile; hold on; grid on; box on;
    plot(td,H.X(:,i),'-','Color',blue,'LineWidth',2);
    plot(td,G.X(:,i),'--','Color',red,'LineWidth',2);
    ylabel([names{i} ' [km]']); xlim([0 td(end)]);
    if i==1, title('Relative position'); legend(labels,'Location','southwest'); end
    if i==3, xlabel('Time [days]'); end
    nexttile; hold on; grid on; box on;
    % Duplicate end times show the impulse jumps at 0 and T_r.
    times = [0;td;td(end)];
    vH = [X0(i+3);H.X(:,i+3);H.Xplus(i+3)];
    vG = [X0(i+3);G.X(:,i+3);G.Xplus(i+3)];
    plot(times,1e6*vH,'-','Color',blue,'LineWidth',2);
    plot(times,1e6*vG,'--','Color',red,'LineWidth',2);
    xlim(td(end)*[-0.025 1.025]); ylabel(['d' names{i} '/dt [mm/s]']);
    if i==1, title('Relative velocity including both impulses'); end
    if i==3, xlabel('Time [days]'); end
end
exportgraphics(fig,fullfile(out,'Optional_P2_components.png'),'Resolution',300);

fig = figure('Name','Optional 1: velocity budget','Color','w','Position',[80 60 1100 450]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile;
bars = bar(1e6*[H.cost;G.cost].');
bars(1).FaceColor = blue; bars(2).FaceColor = red;
grid on; xticklabels({'First burn','Second burn','Total'});
ylabel('\Delta V [mm/s]'); title(sprintf('Rendezvous budget at %.0f days',td(end)));
legend(labels,'Location','northwest');
nexttile;
semilogy(days,1e6*dvH(:,3),'-','Color',blue,'LineWidth',2); hold on;
semilogy(days,1e6*dvG(:,3),'--','Color',red,'LineWidth',2);
xline(td(end),':k','T_r','HandleVisibility','off');
grid on; xlim([days(1) days(end)]);
xlabel('Rendezvous duration [days]'); ylabel('Total \Delta V_r [mm/s]');
title('Duration sensitivity of the linear designs'); legend(labels,'Location','northeast');
exportgraphics(fig,fullfile(out,'Optional_P2_deltaV.png'),'Resolution',300);

fig = figure('Name','Optional 1: duration errors','Color','w','Position',[60 60 1120 480]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
errors = {1e3*sweep.pos,1e6*sweep.vel};
units = {'Position error [m]','Velocity error [mm/s]'};
titles = {'Miss distance at T_r','Residual speed after the second impulse'};
for i = 1:2
    nexttile;
    y = errors{i};
    loglog(sweep.days,y(:,1),'-o','Color',blue,'LineWidth',1.8); hold on;
    loglog(sweep.days,y(:,2),'--s','Color',red,'LineWidth',1.8);
    xline(td(end),':k','HandleVisibility','off');
    grid on; xticks([10 20 45 90 180 365]); xlim([9 400]);
    xlabel('Rendezvous duration [days]'); ylabel(units{i});
    title(titles{i}); legend(labels,'Location','northwest');
end
sgtitle('Nonlinear replay with free propagation continued through any rim crossing');
exportgraphics(fig,fullfile(out,'Optional_P2_duration_errors.png'),'Resolution',300);

fig = figure('Name','Optional 1: nonlinear replay','Color','w','Position',[60 50 1140 760]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
nexttile; hold on; grid on; box on;
plot(H.X(:,1),H.X(:,3),'-','Color',blue,'LineWidth',2);
plot(H.Xnl(:,1),H.Xnl(:,3),'--','Color',blue,'LineWidth',1.6);
plot(G.X(:,1),G.X(:,3),'-','Color',red,'LineWidth',2);
plot(G.Xnl(:,1),G.Xnl(:,3),'--','Color',red,'LineWidth',1.6);
plot(H.Xnl(end,1),H.Xnl(end,3),'s','MarkerFaceColor',blue,'Color',blue);
plot(0,0,'kp','MarkerSize',12,'MarkerFaceColor',[1 0.72 0]);
set(gca,'YDir','reverse'); xlim padded; ylim([X0(3)-1 1]);
xlabel('x, V-bar [km]'); ylabel('z, R-bar [km]');
title('Linear designs and their nonlinear trajectories');
legend({'HCW','HCW replay','Generalized','Generalized replay'},'Location','east');
nexttile; hold on; grid on; box on;
hours = (t-t(end))/3600;
hc = plot(hours,1e3*corrected.clearance,'-','Color',[0 0.48 0.35],'LineWidth',2);
hr = plot(hours,1e3*G.clearance,'--','Color',red,'LineWidth',2);
yline(0,'k:','Rim','LabelHorizontalAlignment','left','HandleVisibility','off');
if ~isempty(G.rimTimes)
    hit = (G.rimTimes(1)-t(end))/3600;
    plot(hit,0,'o','MarkerFaceColor',red,'MarkerEdgeColor','k');
    text(hit-0.8,-19,sprintf('%.2f h early',-hit),'HorizontalAlignment','right','Color',red);
end
plot(0,0,'kp','MarkerSize',12,'MarkerFaceColor',[1 0.72 0]);
xlim([-24 1]); ylim([-40 200]);
xlabel('Time relative to rendezvous [h]'); ylabel('Signed rim clearance [m]');
title('Nonlinear propagation over the final day');
legend([hr hc],{'Generalized burns','Corrected burns'},'Location','northeast');
scales = [1e3 1e6];
for i = 1:2
    nexttile;
    cols = (1:3)+3*(i-1);
    errH = vecnorm(H.Xnl(:,cols)-H.X(:,cols),2,2);
    errG = vecnorm(G.Xnl(:,cols)-G.X(:,cols),2,2);
    semilogy(td(2:end),scales(i)*errH(2:end),'-','Color',blue,'LineWidth',2); hold on;
    semilogy(td(2:end),scales(i)*errG(2:end),'--','Color',red,'LineWidth',2);
    grid on; xlim([0 td(end)]); xlabel('Time [days]'); ylabel(units{i});
    title('Linear prediction vs nonlinear propagation');
    legend(labels,'Location','southeast');
end
exportgraphics(fig,fullfile(out,'Optional_P2_validation.png'),'Resolution',300);
end
