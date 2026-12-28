function save_part3_figure(fig, name)
% SAVE_PART3_FIGURE  Export next to the Part 3 scripts, independent of pwd.
out = fullfile(fileparts(mfilename('fullpath')), [name '.png']);
if exist('exportgraphics','file')
    exportgraphics(fig, out, 'Resolution', 300);
else
    print(fig, out, '-dpng', '-r300');
end
end
