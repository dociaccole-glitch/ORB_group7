function plot_arm(T_L0_J, T_E, colore, nome)
    P = zeros(3, 4);
    for i = 1:3
        P(:,i) = T_L0_J{i}(1:3,4);     % origine del giunto i
    end
    P(:,4) = T_E(1:3,4);               % punta E
    plot3(P(1,:), P(2,:), P(3,:), '-o', 'Color', colore, 'LineWidth', 2.5, ...
          'MarkerFaceColor', colore, 'MarkerSize', 6, 'DisplayName', nome);
end