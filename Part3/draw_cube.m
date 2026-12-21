function draw_cube(c, a, colore, nome)
    % cubo di lato a centrato in c, allineato a F_B
    V = a/2 * [-1 -1 -1;  1 -1 -1;  1  1 -1; -1  1 -1;
               -1 -1  1;  1 -1  1;  1  1  1; -1  1  1] + c(:)';
    F = [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8];
    patch('Vertices', V, 'Faces', F, 'FaceColor', colore, ...
          'FaceAlpha', 0.15, 'EdgeColor', colore, 'DisplayName', nome);
end