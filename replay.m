% Regenerate the PCC column of Supplementary Table S7, rows 81-389, from MATLAB's default
% random stream and compare it with table_s7.csv. Runs in MATLAB and in GNU Octave.
% (Octave's default generator is seeded differently, so it loads MATLAB's start state.)
if exist('OCTAVE_VERSION', 'builtin')
    rand('state', load('mt19937_seed5489_state.txt'));
else
    rng('default');
end
u = rand(753, 1);                    % draws 0-752 (MATLAB index 1-753)
x = 999 + ceil(4001 * u);            % randi([1000 5000])
pcc = -x / 10000;

% rows of Table S7 (first, last) and 0-based draws (first, last)
blocks = [ 81  85 400 404;   86 121 418 453;  122 128 508 514;  129 164 454 489;
          165 171 519 525;  172 189 490 507;  190 214 544 568;  215 300 580 665;
          301 336 670 705;  337 343 746 752;  344 363 706 725;  364 381 706 723;
          382 389 726 733];

fid = fopen('table_s7.csv', 'r');
fgetl(fid);                          % header
pub = zeros(389, 1);
for i = 1:389
    parts = strsplit(fgetl(fid), ',');
    pub(i) = str2double(parts{5});
end
fclose(fid);

same = 0; flip = 0; bad = 0;
for b = 1:size(blocks, 1)
    for j = 0:(blocks(b, 2) - blocks(b, 1))
        r = blocks(b, 1) + j;
        g = pcc(blocks(b, 3) + j + 1);
        if abs(pub(r) - g) < 1e-9
            same = same + 1;
        elseif abs(pub(r) + g) < 1e-9
            flip = flip + 1;
        else
            bad = bad + 1;
        end
    end
end
fprintf('equal including sign: %d; opposite sign: %d; not equal: %d\n', same, flip, bad);
fprintf('%d of %d published PCC values (rows 81-389) equal a generated value in magnitude in MATLAB/Octave.\n', same + flip, same + flip + bad);
if bad > 0
    exit(1);
end
