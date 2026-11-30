clear
clc
% close all

% =====================================================================
% PIV Particle Matching Tool
% =====================================================================
% This script provides an interactive interface for manually selecting
% matching particles between two PIV image frames (A and B). The results
% are used to validate automated PIV systems by providing ground-truth
% particle displacements.
%
% ---------------------------------------------------------------------
% OUTPUT FILE FORMAT (.mat file saved to GTImgs/):
% ---------------------------------------------------------------------
%   p              : [N x 2 x 2] array of selected particle positions in
%                    the CROPPED image coordinate system.
%                       p(i, 1, :) = [x, y] of particle i in image A
%                       p(i, 2, :) = [x, y] of particle i in image B
%   p_orig         : [N x 2 x 2] array of selected particle positions in
%                    the ORIGINAL (uncropped) image coordinate system.
%                    Same indexing as p.
%   np             : Number of valid matched particle pairs (rows of p).
%   surfa          : Vertical coordinate of water surface in image A
%                    (cropped coordinates), one value per cropped column.
%   surfb          : Vertical coordinate of water surface in image B
%                    (cropped coordinates), one value per cropped column.
%   surfa_orig     : Vertical coordinate of water surface in image A in
%                    ORIGINAL (uncropped) image coordinates, one value
%                    per original-image column (full width).
%   surfb_orig     : Vertical coordinate of water surface in image B in
%                    ORIGINAL (uncropped) image coordinates.
%   altmask_offset : Vertical offset (pixels) below the surface used to
%                    construct the alternate mask.
%   xc             : [xmin, xmax] crop bounds (original image coords).
%   yc             : [ymin, ymax] crop bounds (original image coords).
%   exp_name       : Name of the experiment/dataset.
%   image_pair_number : Index of the PIV image pair processed.
% ---------------------------------------------------------------------
% Companion .tif files saved to GTImgs/ contain cropped (and masked)
% versions of the original PIV images for use as ground-truth inputs.
% =====================================================================

LONG = '/media/surflab/LC_Working24/LC/FabMarcNovDec2014/data/Longitudinal/PIVdt10ms_IRlas1_8hz/';
DIRS=dir(LONG);
DIRS=DIRS(3:end);

ii = 1;

exp_name=DIRS(ii).name;

num_of_digits = 3;
load_path = [LONG exp_name];
files=dir([load_path '/PIVRaw/PIV/*.mat']);
number_of_pair=length(files)/2;

% Select image pair number
fprintf('\nDataset "%s" contains %d image pairs (indices 1 to %d).\n', ...
    exp_name, number_of_pair, number_of_pair);

while true
    ip_str = input(sprintf('Enter image pair number to process [1-%d]: ', number_of_pair), 's');
    image_pair_number = str2double(ip_str);
    if ~isnan(image_pair_number) && floor(image_pair_number) == image_pair_number ...
            && image_pair_number >= 1 && image_pair_number <= number_of_pair
        break
    else
        fprintf('Invalid entry. Please enter an integer between 1 and %d.\n', number_of_pair);
    end
end

fprintf('Processing image pair %d.\n\n', image_pair_number);

load([load_path '/PIVRaw/PIV/' exp_name '_Piv_' sprintf(['%0' num2str(num_of_digits) 'd'], image_pair_number) '_a.mat']);
IM_a_full = imgPiv;
load([load_path '/PIVRaw/PIV/' exp_name '_Piv_' sprintf(['%0' num2str(num_of_digits) 'd'], image_pair_number) '_b.mat']);
IM_b_full = imgPiv;

imSurfa = FindSurfaceCapillary([load_path '/PIVRaw/PIVSURF/' exp_name '_Pivsurf_' sprintf(['%0' num2str(num_of_digits) 'd'], image_pair_number) '_a.mat'], findMask = true);
imSurfb = FindSurfaceCapillary([load_path '/PIVRaw/PIVSURF/' exp_name '_Pivsurf_' sprintf(['%0' num2str(num_of_digits) 'd'], image_pair_number) '_b.mat'], findMask = true);

% Save the original (uncropped) surface arrays for use across re-cropping
surfa_orig_full = imSurfa.surfacePIVImg;
surfb_orig_full = imSurfb.surfacePIVImg;

% Output path setup
tifPath = 'GTImgs/';
if ~exist(tifPath, 'dir')
    mkdir(tifPath);
end
outname = [tifPath, exp_name,'-',int2str(image_pair_number),'.mat'];

% ---------- Feature 3: Resume from existing output file? ----------
resume_data = [];
resume_mode = false;
if exist(outname, 'file')
    resp = input(sprintf('An output file "%s" already exists. Resume from it? (y/n): ', outname), 's');
    if strcmpi(resp, 'y')
        resume_data = load(outname);
        resume_mode = true;
        fprintf('Loaded existing output file for resume.\n');
    end
end

% ---------- Feature 5: Handle existing output file (overwrite/rename) ----------
% If we are NOT resuming and the file exists, ask whether to overwrite or rename.
if ~resume_mode && exist(outname, 'file')
    resp = input('Output file exists. Overwrite (o) or rename existing (r)? [o/r]: ', 's');
    if strcmpi(resp, 'r')
        % Find the next available suffix: name1.mat, name2.mat, name3.mat, ...
        [outDir, outBase, outExt] = fileparts(outname);
        k = 1;
        while exist(fullfile(outDir, [outBase, num2str(k), outExt]), 'file')
            k = k + 1;
        end
        newName = fullfile(outDir, [outBase, num2str(k), outExt]);
        movefile(outname, newName);
        fprintf('Renamed existing file to: %s\n', newName);

        % Also rename the companion tif files, if present.
        tifSuffixes = {'_imgA.tif','_imgB.tif','_imgA_mask.tif','_imgB_mask.tif', ...
                       '_imgA_altmask.tif','_imgB_altmask.tif'};
        for s = 1:length(tifSuffixes)
            oldTif = [tifPath, exp_name,'-',int2str(image_pair_number), tifSuffixes{s}];
            if exist(oldTif, 'file')
                [td, tb, te] = fileparts(oldTif);
                newTif = fullfile(td, [tb, num2str(k), te]);
                movefile(oldTif, newTif);
            end
        end
    else
        fprintf('Existing file will be overwritten.\n');
    end
end

% ---------- Feature 4: Choose cropping method ----------
default_xc = [300, 800];
default_yc = [340, 840];

xc = [];
yc = [];

if resume_mode && isfield(resume_data, 'xc') && isfield(resume_data, 'yc')
    resp = input('Resume with the cropping used in the original output file? (y/n): ', 's');
    if strcmpi(resp, 'y')
        xc = resume_data.xc;
        yc = resume_data.yc;
        fprintf('Using saved crop: xc=[%d,%d], yc=[%d,%d]\n', xc(1),xc(2),yc(1),yc(2));
    end
end

if isempty(xc)
    fprintf('\nChoose cropping method:\n');
    fprintf('  [d] Default crop  (xc=[%d,%d], yc=[%d,%d])\n', ...
        default_xc(1), default_xc(2), default_yc(1), default_yc(2));
    fprintf('  [t] Text input of image coordinates\n');
    fprintf('  [g] Graphical box selection\n');
    crop_choice = input('Select [d/t/g]: ', 's');

    switch lower(crop_choice)
        case 't'
            xc(1) = input('Enter xmin: ');
            xc(2) = input('Enter xmax: ');
            yc(1) = input('Enter ymin: ');
            yc(2) = input('Enter ymax: ');
        case 'g'
            figure(99); clf;
            imagesc(IM_a_full, [0,200]); colormap gray; daspect([1,1,1]);
            title('Draw crop rectangle on image A, then double-click to confirm');
            h = drawrectangle();
            wait(h);
            pos = h.Position;  % [x, y, w, h]
            xc = round([pos(1), pos(1)+pos(3)]);
            yc = round([pos(2), pos(2)+pos(4)]);
            close(99);
        otherwise
            xc = default_xc;
            yc = default_yc;
    end
    % Clamp to image extents
    xc(1) = max(1, xc(1));   xc(2) = min(size(IM_a_full,2), xc(2));
    yc(1) = max(1, yc(1));   yc(2) = min(size(IM_a_full,1), yc(2));
    fprintf('Crop chosen: xc=[%d,%d], yc=[%d,%d]\n', xc(1),xc(2),yc(1),yc(2));
end

% Apply cropping
IM_a_mask_full = IM_a_full .* imSurfa.mask;
IM_b_mask_full = IM_b_full .* imSurfb.mask;
IM_a = IM_a_full(yc(1):yc(2), xc(1):xc(2));
IM_b = IM_b_full(yc(1):yc(2), xc(1):xc(2));
IM_a_mask = IM_a_mask_full(yc(1):yc(2), xc(1):xc(2));
IM_b_mask = IM_b_mask_full(yc(1):yc(2), xc(1):xc(2));

% Surface in cropped coordinates
imSurfa.MPTVSurf = surfa_orig_full(xc(1):xc(2)) - yc(1);
imSurfb.MPTVSurf = surfb_orig_full(xc(1):xc(2)) - yc(1);

% Initialize state (possibly from resume)
clicking = true;
ab = 1;

if resume_mode
    % If resuming with different crop, transform original-coordinate
    % particle positions into the new cropped frame.
    if isfield(resume_data, 'p_orig') && ~isempty(resume_data.p_orig)
        p_orig = resume_data.p_orig;
        p = nan(size(p_orig));
        p(:,:,1) = p_orig(:,:,1) - xc(1);  % shift x
        p(:,:,2) = p_orig(:,:,2) - yc(1);  % shift y
    elseif isfield(resume_data, 'p')
        % Backward-compatibility: assume saved p was in the same crop
        p = resume_data.p;
        p_orig = nan(size(p));
        p_orig(:,:,1) = p(:,:,1) + xc(1);
        p_orig(:,:,2) = p(:,:,2) + yc(1);
    else
        p = nan(1,2,2);
        p_orig = nan(1,2,2);
    end
    np = resume_data.np;
    if isfield(resume_data, 'altmask_offset')
        altmask_offset = resume_data.altmask_offset;
    else
        altmask_offset = 10;
    end
    i = np + 1;   % continue at next particle
    % Make sure p has a NaN row at index i for new selection
    if size(p,1) < i
        p(i,:,:) = nan;
        p_orig(i,:,:) = nan;
    end
    fprintf('Resumed with %d existing particles. Continuing at particle %d.\n', np, i);
else
    np = 1;
    i = 1;
    p = nan(1,2,2);
    p_orig = nan(1,2,2);
    altmask_offset = 10;
end


xli = [1, size(IM_a,2)];
yli = [1, size(IM_a,1)];
xl = xli;
yl = yli;

% ---------- Feature 1: One-time console output describing input options ----------
fprintf('\n=====================================================\n');
fprintf('  PIV Particle Matching - Input Options\n');
fprintf('=====================================================\n');
fprintf('  Click (left mouse button) : Select particle location at cursor\n');
fprintf('  a : Switch to image A\n');
fprintf('  d : Switch to image B\n');
fprintf('  s : Save current particle pair and advance to next particle\n');
fprintf('      (must have selections in BOTH frames first)\n');
fprintf('  m : Modify a previous particle -- click near it to select by proximity\n');
fprintf('  n : Jump to a specific particle index (you will be prompted)\n');
fprintf('  z : Zoom -- click two points to set x extents, then two for y\n');
fprintf('  o : Reset zoom to original (full cropped image)\n');
fprintf('  x : Increase altmask offset by 1 pixel (push mask deeper into water)\n');
fprintf('  w : Decrease altmask offset by 1 pixel\n');
fprintf('  e : Exit (you will be asked to confirm)\n');
fprintf('-----------------------------------------------------\n');
fprintf('  Red line   : Detected water surface\n');
fprintf('  Blue line  : Surface + altmask offset (top of altmask region)\n');
fprintf('  Red +      : Previously selected particle locations\n');
fprintf('  Green +    : Currently selected particle in this frame\n');
fprintf('=====================================================\n\n');

% Set up figure ONCE (big speedup -- avoids re-creating image object each iteration)
hFig = figure(1); clf(hFig);
hAx  = axes('Parent', hFig);
hImg = imagesc(hAx, IM_a, [0 200]);
hold(hAx, 'on');
colormap(hAx, 'gray');
daspect(hAx, [1 1 1]);
xlim(hAx, xl); ylim(hAx, yl);

% Surface lines (created once, updated via YData later)
hSurf    = plot(hAx, imSurfa.MPTVSurf, '-r');
hSurfAlt = plot(hAx, imSurfa.MPTVSurf + altmask_offset, '-b');

% Particle marker handles (created once, updated via XData/YData later)
hPrev = plot(hAx, nan, nan, '+r', 'MarkerSize', 5);
hCurr = plot(hAx, nan, nan, '+g', 'MarkerSize', 5);

hTitle = title(hAx, '');

needs_marker_update = true;   % only update markers when something changed

% Main interactive loop
while clicking

    % --- Update image + surface lines (cheap: just swap CData / YData) ---
    if ab == 1
        set(hImg,    'CData', IM_a);
        set(hSurf,   'YData', imSurfa.MPTVSurf);
        set(hSurfAlt,'YData', imSurfa.MPTVSurf + altmask_offset);
        set(hTitle,  'String', sprintf('Particle Num. %d,    Img. A', i));
    else
        set(hImg,    'CData', IM_b);
        set(hSurf,   'YData', imSurfb.MPTVSurf);
        set(hSurfAlt,'YData', imSurfb.MPTVSurf + altmask_offset);
        set(hTitle,  'String', sprintf('Particle Num. %d,    Img. B', i));
    end

    % --- Update particle markers only when needed ---
    if needs_marker_update
        if i > 1
            set(hPrev, 'XData', squeeze(p(1:i-1,ab,1)), ...
                       'YData', squeeze(p(1:i-1,ab,2)));
        else
            set(hPrev, 'XData', nan, 'YData', nan);
        end
        if size(p,1) >= i && ~any(isnan(p(i,ab,:)))
            set(hCurr, 'XData', p(i,ab,1), 'YData', p(i,ab,2));
        else
            set(hCurr, 'XData', nan, 'YData', nan);
        end
        needs_marker_update = false;
    else
        % Markers for previous particles are per-frame (A vs B), so we
        % still need to refresh their per-frame coordinates on a/d switch:
        if i > 1
            set(hPrev, 'XData', squeeze(p(1:i-1,ab,1)), ...
                       'YData', squeeze(p(1:i-1,ab,2)));
        end
        if size(p,1) >= i && ~any(isnan(p(i,ab,:)))
            set(hCurr, 'XData', p(i,ab,1), 'YData', p(i,ab,2));
        else
            set(hCurr, 'XData', nan, 'YData', nan);
        end
    end

    if ab == 1
        disp('select particle in image A')
    else
        disp('select particle in image B')
    end

    [x, y, ip] = ginput(1);
    % disp(ip)

    if ip == 'a'
        ab = 1;
    elseif ip == 'd'
        ab = 2;
    elseif ip == 1
        p(i,ab,:)      = [x, y];
        p_orig(i,ab,:) = [x + xc(1), y + yc(1)];
        needs_marker_update = true;
    elseif ip == 'n'
        ip = input('Enter particle index to jump to: ','s');
        nip = str2double(ip);
        if ~isnan(nip) && floor(nip) == nip && nip >= 1 && nip <= np+1
            i = nip;
            ab = 1;
            needs_marker_update = true;
        else
            disp('Invalid particle index.')
        end

    elseif ip == 'm'
    % Click-to-select: pick the previously-recorded particle nearest
    % the user's click in the CURRENT frame (A or B), then jump to
    % that particle index so it can be re-selected/modified.
        if np < 1
            disp('No previous particles to modify.')
        else
            disp('Click near the particle you want to modify')
            [xm, ym] = ginput(1);
            % Distances to all previously-recorded particles in this frame
            dx = squeeze(p(1:np, ab, 1)) - xm;
            dy = squeeze(p(1:np, ab, 2)) - ym;
            d2 = dx.^2 + dy.^2;
            [~, idx] = min(d2, [], 'omitnan');
            i = idx;
            ab = 1;
            needs_marker_update = true;
            fprintf('Selected particle %d for modification.\n', i);
        end
    elseif ip == 's'
        if any(isnan(p(i,:,:)))
            disp('you have not selected a particle in both frames')
        else
            np = max(np, i);
            i = np + 1;
            ab = 1;
            if size(p,1) < i
                p(i,:,:) = nan;
                p_orig(i,:,:) = nan;
            end
            needs_marker_update = true;
        end
    elseif ip == 'e'
        ipf = input('are you sure you are finished? (y,n): ','s');
        if strcmpi(ipf,'y')
            clicking = false;
        end
    elseif ip == 'z'
        disp('select x extents')
        [x2,~] = ginput(2);
        disp('select y extents')
        [~,y2] = ginput(2);
        xl(1) = min(x2);  xl(2) = max(x2);
        yl(1) = min(y2);  yl(2) = max(y2);
        xlim(hAx, xl); ylim(hAx, yl);
    elseif ip == 'o'
        xl = xli;  yl = yli;
        xlim(hAx, xl); ylim(hAx, yl);
    elseif ip == 'x'
        altmask_offset = altmask_offset + 1;
    elseif ip == 'w'
        altmask_offset = altmask_offset - 1;
    end
end

% Trim trailing NaN row(s) from particle arrays
% (the loop pre-extends p with a NaN row for the "next" particle)
while size(p,1) > 0 && any(isnan(p(end,:,:)),'all')
    p = p(1:end-1,:,:);
    p_orig = p_orig(1:end-1,:,:);
end
np = size(p,1);

% Build alternate masks based on (possibly updated) altmask_offset
imSurfa.altmask = zeros(size(IM_a));
imSurfb.altmask = zeros(size(IM_b));

for k = 1:length(imSurfa.MPTVSurf)
    ya = round(imSurfa.MPTVSurf(k) + altmask_offset);
    yb = round(imSurfb.MPTVSurf(k) + altmask_offset);
    ya = max(1, min(size(IM_a,1), ya));
    yb = max(1, min(size(IM_b,1), yb));
    imSurfa.altmask(ya:end, k) = 1;
    imSurfb.altmask(yb:end, k) = 1;
end
IM_a_altmask = IM_a .* imSurfa.altmask;
IM_b_altmask = IM_b .* imSurfb.altmask;

% Write results
imwrite(uint8(IM_a),       [tifPath, exp_name,'-',int2str(image_pair_number), '_imgA.tif'])
imwrite(uint8(IM_b),       [tifPath, exp_name,'-',int2str(image_pair_number), '_imgB.tif'])
imwrite(uint8(IM_a_mask),  [tifPath, exp_name,'-',int2str(image_pair_number), '_imgA_mask.tif'])
imwrite(uint8(IM_b_mask),  [tifPath, exp_name,'-',int2str(image_pair_number), '_imgB_mask.tif'])
imwrite(uint8(IM_a_altmask),[tifPath, exp_name,'-',int2str(image_pair_number), '_imgA_altmask.tif'])
imwrite(uint8(IM_b_altmask),[tifPath, exp_name,'-',int2str(image_pair_number), '_imgB_altmask.tif'])

% Surfaces in cropped coordinates
surfa = imSurfa.MPTVSurf;
surfb = imSurfb.MPTVSurf;

% Surfaces in original (uncropped) image coordinates
surfa_orig = surfa_orig_full;
surfb_orig = surfb_orig_full;

save(outname, "p", "p_orig", "np", ...
              "surfa", "surfb", "surfa_orig", "surfb_orig", ...
              "altmask_offset", "xc", "yc", ...
              "exp_name", "image_pair_number")

fprintf('\nResults saved to: %s\n', outname);
fprintf('Number of matched particles: %d\n', np);