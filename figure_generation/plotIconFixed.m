function h = plotIconFixed(ax, jpgFile, xy, iconWidthPx)
%PLOTICONFIXED Place a fixed-pixel-size image at a data coordinate.
%
%   h = plotIconFixed(ax, jpgFile, xy, iconWidthPx)
%
% Inputs
%   ax          Target axes handle.
%   jpgFile     Filename of JPG image.
%   xy          [x y] data coordinate for CENTER of icon.
%   iconWidthPx Width of icon in screen pixels.
%
% Output
%   h.axes      Overlay axes containing the icon.
%   h.image     Image graphics object.
%
% Example
%   fig = figure;
%   ax = axes(fig);
%   x = linspace(0,10,500);
%   plot(ax,x,sin(x));
%
%   plotIconFixed(ax,'car.jpg',   [2 sin(2)],40);
%   plotIconFixed(ax,'plane.jpg', [5 sin(5)],50);
%
% Notes
%   - The icon remains a fixed size on screen during zoom/pan/resize.
%   - Multiple icons in one figure share a single resize callback.
%   - Existing figure SizeChangedFcn callbacks are preserved.
%   - Designed for ordinary 2-D Cartesian axes.

    %--------------------------------------------------------------
    % Constants
    %--------------------------------------------------------------
    registryKey = 'plotIconFixedRegistry_v4';
    dataKey     = 'plotIconFixedData';
    listenerKey = 'plotIconFixedListeners';

    %--------------------------------------------------------------
    % Validate inputs
    %--------------------------------------------------------------
    if ~isgraphics(ax,'axes')
        error('plotIconFixed:InvalidAxes', ...
            'First input must be a valid MATLAB axes handle.');
    end

    if ~isnumeric(xy) || numel(xy) ~= 2 || any(~isfinite(xy))
        error('plotIconFixed:InvalidCoordinate', ...
            'xy must be a finite numeric two-element vector [x y].');
    end

    if ~isnumeric(iconWidthPx) || ~isscalar(iconWidthPx) || ...
            ~isfinite(iconWidthPx) || iconWidthPx <= 0
        error('plotIconFixed:InvalidSize', ...
            'iconWidthPx must be a positive finite scalar.');
    end

    xy = double(xy(:).');

    %--------------------------------------------------------------
    % Read image
    %--------------------------------------------------------------
    img = imread(jpgFile);

    [nRows,nCols,~] = size(img);

    if nRows == 0 || nCols == 0
        error('plotIconFixed:EmptyImage', ...
            'The image file contains no image data.');
    end

    iconHeightPx = iconWidthPx * nRows / nCols;

    %--------------------------------------------------------------
    % Find parent figure
    %--------------------------------------------------------------
    fig = ancestor(ax,'figure');

    if isempty(fig) || ~isgraphics(fig)
        error('plotIconFixed:NoFigure', ...
            'The supplied axes does not belong to a valid figure.');
    end

    % Save current axes because creation of a new axes normally
    % changes fig.CurrentAxes.
    oldCurrentAxes = fig.CurrentAxes;

    %--------------------------------------------------------------
    % Create overlay axes
    %--------------------------------------------------------------
    iconAx = axes( ...
        'Parent',           fig, ...
        'Units',            'pixels', ...
        'Position',         [1 1 iconWidthPx iconHeightPx], ...
        'Visible',          'off', ...
        'Color',            'none', ...
        'HitTest',          'off', ...
        'HandleVisibility', 'off');

    % PickableParts is not available in every old MATLAB version.
    if isprop(iconAx,'PickableParts')
        iconAx.PickableParts = 'none';
    end

    %--------------------------------------------------------------
    % Create image
    %
    % Use image() rather than imshow() so Image Processing Toolbox
    % is not required.
    %--------------------------------------------------------------
    hImage = image( ...
        'Parent', iconAx, ...
        'CData',  img, ...
        'XData',  [1 nCols], ...
        'YData',  [1 nRows], ...
        'HitTest','off');

    if isprop(hImage,'PickableParts')
        hImage.PickableParts = 'none';
    end

    % Explicit image coordinate system
    iconAx.XLim = [0.5 nCols + 0.5];
    iconAx.YLim = [0.5 nRows + 0.5];
    iconAx.YDir = 'reverse';

    % Keep axes decorations hidden.
    iconAx.Visible = 'off';

    % Restore original current axes.
    if ~isempty(oldCurrentAxes) && isgraphics(oldCurrentAxes)
        fig.CurrentAxes = oldCurrentAxes;
    end

    %--------------------------------------------------------------
    % Store all information needed to reposition this icon.
    %--------------------------------------------------------------
    iconData.ax           = ax;
    iconData.fig          = fig;
    iconData.xy           = xy;
    iconData.widthPx      = iconWidthPx;
    iconData.heightPx     = iconHeightPx;
    iconData.image        = hImage;

    setappdata(iconAx,dataKey,iconData);

    %--------------------------------------------------------------
    % Add listeners to axes properties.
    %
    % Some graphics properties differ in observability between
    % MATLAB releases. Unsupported listeners are simply skipped.
    % XLim and YLim are included first because they are the most
    % important for zooming and panning.
    %--------------------------------------------------------------
    listeners = {};

    propertiesToWatch = { ...
        'XLim', ...
        'YLim', ...
        'Position', ...
        'XDir', ...
        'YDir', ...
        'XScale', ...
        'YScale', ...
        'DataAspectRatio', ...
        'DataAspectRatioMode', ...
        'PlotBoxAspectRatio', ...
        'PlotBoxAspectRatioMode'};

    for k = 1:numel(propertiesToWatch)

        prop = propertiesToWatch{k};

        try
            L = addlistener( ...
                ax, prop, 'PostSet', ...
                @(~,~) plotIconFixedUpdateIcon(iconAx));

            listeners{end+1} = L; %#ok<AGROW>

        catch
            % Property may not be SetObservable in some MATLAB
            % releases. Ignoring it provides compatibility rather
            % than causing creation of the icon to fail.
        end
    end

    % Listener objects must remain referenced or MATLAB may destroy them.
    setappdata(iconAx,listenerKey,listeners);

    %--------------------------------------------------------------
    % Register icon with the figure-wide resize dispatcher.
    %--------------------------------------------------------------
    if isappdata(fig,registryKey)

        registry = getappdata(fig,registryKey);

        % If some other code replaced SizeChangedFcn after our
        % dispatcher was installed, preserve that new callback and
        % reinstall the dispatcher.
        if ~isequal(fig.SizeChangedFcn,registry.dispatcher)

            registry.oldSizeChangedFcn = fig.SizeChangedFcn;
            registry.dispatcher = @plotIconFixedFigureResize;

            fig.SizeChangedFcn = registry.dispatcher;
        end

    else

        registry.oldSizeChangedFcn = fig.SizeChangedFcn;
        registry.dispatcher        = @plotIconFixedFigureResize;
        registry.iconAxes          = {};

        fig.SizeChangedFcn = registry.dispatcher;
    end

    registry.iconAxes{end+1} = iconAx;

    setappdata(fig,registryKey,registry);

    %--------------------------------------------------------------
    % Remove the registry entry automatically if this icon is deleted.
    %--------------------------------------------------------------
    iconAx.DeleteFcn = @plotIconFixedDeleteIcon;

    %--------------------------------------------------------------
    % Initial placement
    %--------------------------------------------------------------
    plotIconFixedUpdateIcon(iconAx);

    %--------------------------------------------------------------
    % Return handles
    %--------------------------------------------------------------
    h.axes  = iconAx;
    h.image = hImage;

end


%==================================================================
% Update one icon
%==================================================================
function plotIconFixedUpdateIcon(iconAx)

    dataKey = 'plotIconFixedData';

    if ~isgraphics(iconAx,'axes')
        return
    end

    if ~isappdata(iconAx,dataKey)
        return
    end

    d = getappdata(iconAx,dataKey);

    ax     = d.ax;
    hImage = d.image;

    if ~isgraphics(ax,'axes') || ~isgraphics(hImage)
        return
    end

    %--------------------------------------------------------------
    % Determine actual plot-box position in figure pixels.
    %--------------------------------------------------------------
    plotPos = plotIconFixedGetPlotBoxPosition(ax);

    if any(~isfinite(plotPos)) || plotPos(3) <= 0 || plotPos(4) <= 0
        hImage.Visible = 'off';
        return
    end

    xl = ax.XLim;
    yl = ax.YLim;

    x = d.xy(1);
    y = d.xy(2);

    %--------------------------------------------------------------
    % X coordinate -> fractional plot position
    %--------------------------------------------------------------
    if strcmpi(ax.XScale,'log')

        if x <= 0 || any(xl <= 0)
            hImage.Visible = 'off';
            return
        end

        denom = log10(xl(2)) - log10(xl(1));

        if denom == 0
            hImage.Visible = 'off';
            return
        end

        fx = (log10(x) - log10(xl(1))) / denom;

    else

        denom = xl(2) - xl(1);

        if denom == 0
            hImage.Visible = 'off';
            return
        end

        fx = (x - xl(1)) / denom;
    end

    %--------------------------------------------------------------
    % Y coordinate -> fractional plot position
    %--------------------------------------------------------------
    if strcmpi(ax.YScale,'log')

        if y <= 0 || any(yl <= 0)
            hImage.Visible = 'off';
            return
        end

        denom = log10(yl(2)) - log10(yl(1));

        if denom == 0
            hImage.Visible = 'off';
            return
        end

        fy = (log10(y) - log10(yl(1))) / denom;

    else

        denom = yl(2) - yl(1);

        if denom == 0
            hImage.Visible = 'off';
            return
        end

        fy = (y - yl(1)) / denom;
    end

    %--------------------------------------------------------------
    % Handle reversed axes
    %--------------------------------------------------------------
    if strcmpi(ax.XDir,'reverse')
        fx = 1 - fx;
    end

    if strcmpi(ax.YDir,'reverse')
        fy = 1 - fy;
    end

    %--------------------------------------------------------------
    % Hide icon when its CENTER lies outside the axes.
    %--------------------------------------------------------------
    if ~isfinite(fx) || ~isfinite(fy) || ...
            fx < 0 || fx > 1 || fy < 0 || fy > 1

        hImage.Visible = 'off';
        return
    end

    %--------------------------------------------------------------
    % Convert fractional axes coordinates to figure pixels.
    %--------------------------------------------------------------
    xPixel = plotPos(1) + fx * plotPos(3);
    yPixel = plotPos(2) + fy * plotPos(4);

    % Position overlay axes so image center is at data coordinate.
    iconAx.Position = [ ...
        xPixel - d.widthPx/2, ...
        yPixel - d.heightPx/2, ...
        d.widthPx, ...
        d.heightPx];

    hImage.Visible = 'on';

end


%==================================================================
% Determine actual plotting rectangle inside an axes
%==================================================================
function p = plotIconFixedGetPlotBoxPosition(ax)

    % getpixelposition(...,true) gives a position relative to the
    % figure even if the axes is inside another container.
    p0 = getpixelposition(ax,true);

    W = p0(3);
    H = p0(4);

    if W <= 0 || H <= 0
        p = [NaN NaN NaN NaN];
        return
    end

    % By default the plot box fills the axes Position.
    desiredRatio = W / H;

    % PlotBoxAspectRatio explicitly constrains the visible plot box.
    if strcmpi(ax.PlotBoxAspectRatioMode,'manual')

        r = ax.PlotBoxAspectRatio;

        if numel(r) >= 2 && r(2) ~= 0
            desiredRatio = r(1) / r(2);
        end

    elseif strcmpi(ax.DataAspectRatioMode,'manual')

        dar = ax.DataAspectRatio;

        % X range
        if strcmpi(ax.XScale,'log')
            if any(ax.XLim <= 0)
                p = [NaN NaN NaN NaN];
                return
            end
            dx = diff(log10(ax.XLim));
        else
            dx = diff(ax.XLim);
        end

        % Y range
        if strcmpi(ax.YScale,'log')
            if any(ax.YLim <= 0)
                p = [NaN NaN NaN NaN];
                return
            end
            dy = diff(log10(ax.YLim));
        else
            dy = diff(ax.YLim);
        end

        if numel(dar) >= 2 && dar(1) ~= 0 && dar(2) ~= 0 && dy ~= 0
            desiredRatio = (dx / dar(1)) / (dy / dar(2));
        end
    end

    if ~isfinite(desiredRatio) || desiredRatio <= 0
        p = p0;
        return
    end

    currentRatio = W / H;

    % Fit the constrained plot box inside the axes Position.
    if currentRatio > desiredRatio

        plotH = H;
        plotW = H * desiredRatio;

    else

        plotW = W;
        plotH = W / desiredRatio;
    end

    % MATLAB centers a constrained plot box within the axes rectangle.
    left   = p0(1) + (W - plotW)/2;
    bottom = p0(2) + (H - plotH)/2;

    p = [left bottom plotW plotH];

end


%==================================================================
% Shared figure resize callback
%==================================================================
function plotIconFixedFigureResize(src,evt)

    registryKey = 'plotIconFixedRegistry_v4';

    if ~isgraphics(src) || ~isappdata(src,registryKey)
        return
    end

    registry = getappdata(src,registryKey);

    %--------------------------------------------------------------
    % First call any SizeChangedFcn that existed before us.
    %
    % This is done first because that callback may itself reposition
    % axes or panels.
    %--------------------------------------------------------------
    oldCallback = registry.oldSizeChangedFcn;

    if ~isempty(oldCallback) && ...
            ~isequal(oldCallback,registry.dispatcher)

        plotIconFixedInvokeCallback(oldCallback,src,evt);
    end

    % The old callback could theoretically have changed the registry,
    % so retrieve it again.
    if ~isgraphics(src) || ~isappdata(src,registryKey)
        return
    end

    registry = getappdata(src,registryKey);

    %--------------------------------------------------------------
    % Update every icon belonging to this figure.
    %--------------------------------------------------------------
    keep = true(size(registry.iconAxes));

    for k = 1:numel(registry.iconAxes)

        iconAx = registry.iconAxes{k};

        if isgraphics(iconAx,'axes')

            plotIconFixedUpdateIcon(iconAx);

        else

            keep(k) = false;
        end
    end

    % Remove stale handles if necessary.
    if any(~keep)
        registry.iconAxes = registry.iconAxes(keep);
        setappdata(src,registryKey,registry);
    end

end


%==================================================================
% Execute pre-existing SizeChangedFcn
%==================================================================
function plotIconFixedInvokeCallback(cb,src,evt)

    if isempty(cb)
        return
    end

    if isa(cb,'function_handle')

        cb(src,evt);

    elseif iscell(cb)

        if ~isempty(cb)
            feval(cb{1},src,evt,cb{2:end});
        end

    elseif ischar(cb)

        % Character callbacks are retained for compatibility with
        % older MATLAB code.
        evalin('base',cb);

    elseif isstring(cb) && isscalar(cb)

        evalin('base',char(cb));

    end

end


%==================================================================
% Remove deleted icon from figure registry
%==================================================================
function plotIconFixedDeleteIcon(iconAx,~)

    registryKey = 'plotIconFixedRegistry_v4';
    dataKey     = 'plotIconFixedData';

    % Retrieve figure before graphics deletion progresses too far.
    fig = [];

    if isappdata(iconAx,dataKey)
        d = getappdata(iconAx,dataKey);
        fig = d.fig;
    end

    if isempty(fig) || ~isgraphics(fig)
        return
    end

    % If entire figure is being deleted there is nothing to clean up.
    if isprop(fig,'BeingDeleted') && strcmpi(fig.BeingDeleted,'on')
        return
    end

    if ~isappdata(fig,registryKey)
        return
    end

    registry = getappdata(fig,registryKey);

    % Remove this icon and any other stale icon handles.
    keep = true(size(registry.iconAxes));

    for k = 1:numel(registry.iconAxes)

        h = registry.iconAxes{k};

        if ~isgraphics(h) || isequal(h,iconAx)
            keep(k) = false;
        end
    end

    registry.iconAxes = registry.iconAxes(keep);

    %--------------------------------------------------------------
    % If no icons remain, restore the original SizeChangedFcn.
    %--------------------------------------------------------------
    if isempty(registry.iconAxes)

        % Only restore it if our dispatcher is still installed.
        % This avoids overwriting a callback installed later by
        % somebody else's code.
        if isequal(fig.SizeChangedFcn,registry.dispatcher)
            fig.SizeChangedFcn = registry.oldSizeChangedFcn;
        end

        rmappdata(fig,registryKey);

    else

        setappdata(fig,registryKey,registry);
    end

end