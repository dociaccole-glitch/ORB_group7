function plot_optional_arm(out,A,t,q,qd,qdd,tau,P,tip,direct)
% Plot the approach before contact. Positions in F_B are in metres.
blue = [0 0.36 0.71]; red = [0.82 0.20 0.06]; green = [0 0.48 0.35];
gold = [1 0.78 0.28];
fig = figure('Name','Optional 2: approach','Color','w','Position',[60 60 1120 525]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile; hold on; grid on; box on; axis equal;
draw_box([0;0;0],A.a0,[0.58 0.66 0.74]);
draw_box(A.chaserCentre,A.ach,gold);
for k = round(linspace(1,numel(t),7))
    plot3(P(1,:,k),P(2,:,k),P(3,:,k),'-','Color',[0.75 0.79 0.82]);
end
h0 = plot3(P(1,:,1),P(2,:,1),P(3,:,1),'-o','Color',[0.25 0.28 0.31], ...
    'MarkerFaceColor','w','LineWidth',2);
hg = plot3(P(1,:,end),P(2,:,end),P(3,:,end),'-o','Color',green, ...
    'MarkerFaceColor','w','LineWidth',2);
hp = plot3(tip(:,1),tip(:,2),tip(:,3),'-','Color',blue,'LineWidth',2.2);
plot3(A.rD(1),A.rD(2),A.rD(3),'kp','MarkerFaceColor',gold,'MarkerSize',13);
view(38,23); xlabel('x_B [m]'); ylabel('y_B [m]'); zlabel('z_B [m]');
title(sprintf('Approach to D over %.0f s',t(end)));
legend([h0 hg hp],{'Initial pose','Grasp','Tip path'},'Location','northwest');

% Projection near the lower face. Both tip curves lie within the y slab
% in this view. The clearance check itself uses all three coordinates.
nexttile; hold on; grid on; box on;
x = A.rD(1); z = A.rD(3); a = A.ach/2;
fill(x+[-a a a -a],z+[0 0 2*a 2*a],gold,'FaceAlpha',0.25,'EdgeColor',[0.7 0.5 0.1]);
text(x+0.07,z+0.11,'Chaser','Color',[0.42 0.29 0.06],'FontWeight','bold');
hd = plot(direct(:,1),direct(:,3),'--','Color',red,'LineWidth',2);
hs = plot(tip(:,1),tip(:,3),'-','Color',blue,'LineWidth',2.2);
ht = plot(x,z,'kp','MarkerFaceColor',gold,'MarkerSize',13);
xlim(x+[-0.1 1.15]); ylim(z+[-0.15 0.15]);
xlabel('x_B [m]'); ylabel('z_B [m]'); title('Final approach in the x_B-z_B plane');
legend([hd hs ht],{'Direct interpolation','Planned approach','Fixture D'},'Location','southwest');
exportgraphics(fig,fullfile(out,'Optional_P3_approach.png'),'Resolution',300);

fig = figure('Name','Optional 2: joint motion and torques','Color','w', ...
    'Position',[60 50 1140 735]);
tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
data = {rad2deg(q),rad2deg(qd),rad2deg(qdd),tau};
titles = {'Joint angles','Angular rates','Angular accelerations','Motor torques before contact'};
units = {'Angle [deg]','Rate [deg/s]','Acceleration [deg/s^2]','Torque [N m]'};
for k = 1:4
    nexttile; hold on; grid on; box on;
    y = data{k};
    plot(t,y(:,1),'-','Color',blue,'LineWidth',2);
    plot(t,y(:,2),'--','Color',red,'LineWidth',2);
    plot(t,y(:,3),'-.','Color',green,'LineWidth',2);
    xlim([0 t(end)]); ylim padded;
    title(titles{k}); xlabel('Time [s]'); ylabel(units{k});
    if k==1, legend({'Joint 1','Joint 2','Joint 3'},'Location','east'); end
end
exportgraphics(fig,fullfile(out,'Optional_P3_motion_torques.png'),'Resolution',300);
end

function draw_box(c,side,color)
vertices = c.' + side/2*[-1 -1 -1; 1 -1 -1; 1 1 -1; -1 1 -1; ...
                         -1 -1  1; 1 -1  1; 1 1  1; -1 1  1];
faces = [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8];
patch('Faces',faces,'Vertices',vertices,'FaceColor',color,'FaceAlpha',0.28, ...
    'EdgeColor',0.6*color);
end
