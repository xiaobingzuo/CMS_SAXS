function SWAXSmerge(varargin)
%SWAXSMERGE  GUI to merge simultaneous 1D SAXS and WAXS datasets.
%
%  Usage:  SWAXSmerge
%
%  Workflow:
%    1. Click "Load Log" and choose the measurement log file.
%    2. Click sample name(s) in the listbox to display SAXS + WAXS curves.
%    3. Enable "Merge Mode" — two vertical lines mark the overlap region.
%    4. Adjust q1 (red) and q2 (blue) if needed, then click
%       "Merge Single" or "Merge Batch".
%
%  File naming convention (example sample "test239"):
%    SAXS 1D file : <logdir>/SAXS/Averaged/Stest239_00028_00001.dat
%    WAXS 1D file : <logdir>/WAXS/Averaged/Wtest239_00028_00001.dat
%    Merged file  : <logdir>/SWAXS/Merged/SWtest239_00028_00001.dat
%
%  Merge model:  alpha * I_WAXS - beta  =  I_SAXS  (overlap region)
%  alpha and beta are determined by linear least-squares.

% ----------------------------------------------------------------
%  Prevent multiple instances
% ----------------------------------------------------------------
hFig = findobj(0, 'Tag', 'SWAXSmerge_Fig');
if ~isempty(hFig)
    figure(hFig(1));
    return;
end

warning('off', 'MATLAB:Axes:NegativeDataInLogAxis');
buildGUI();


%% ================================================================
%  BUILD THE GUI
%% ================================================================
function buildGUI()

FW = 1200;  FH = 760;
scr = get(0, 'ScreenSize');

hFig = figure( ...
    'Tag',              'SWAXSmerge_Fig', ...
    'Name',             'SWAXSmerge — SAXS/WAXS 1D Data Merger', ...
    'NumberTitle',      'off', ...
    'MenuBar',          'none', ...
    'ToolBar',          'figure', ...
    'Units',            'pixels', ...
    'Position',         [max(1, scr(3)/2-FW/2), max(1, scr(4)/2-FH/2), FW, FH], ...
    'Resize',           'on', ...
    'ResizeFcn',        @resizeFcn, ...
    'CloseRequestFcn',  @closeFcn, ...
    'HandleVisibility', 'callback');

% -- Main plot axes
hAxes = axes( ...
    'Parent', hFig, ...
    'Tag',    'hAxes', ...
    'Box',    'on', ...
    'XGrid',  'on', ...
    'YGrid',  'on', ...
    'Units',  'pixels');
xlabel(hAxes, 'q (Å^{-1})');
ylabel(hAxes, 'I(q)');
title(hAxes,  'SAXS (solid) / WAXS (dashed)');

% ---- Left panel controls ----------------------------------------

uicontrol(hFig, 'Style', 'pushbutton', ...
    'String',   'Load Log', ...
    'Tag',      'btnLoadLog', ...
    'FontWeight','bold', ...
    'TooltipString', 'Select measurement log file', ...
    'Callback', @loadLogCallback);

uicontrol(hFig, 'Style', 'pushbutton', ...
    'String',   'All', ...
    'Tag',      'btnAll', ...
    'TooltipString', 'Select all samples', ...
    'Callback', @selectAllCallback);

uicontrol(hFig, 'Style', 'pushbutton', ...
    'String',   'None', ...
    'Tag',      'btnNone', ...
    'TooltipString', 'Deselect all', ...
    'Callback', @deselectAllCallback);

uicontrol(hFig, 'Style', 'text', ...
    'String',   '(no log file loaded)', ...
    'Tag',      'lblLogFile', ...
    'HorizontalAlignment', 'left', ...
    'FontSize',  7);

uicontrol(hFig, 'Style', 'text', ...
    'String',   '0 measurements', ...
    'Tag',      'lblNMeas', ...
    'HorizontalAlignment', 'left', ...
    'ForegroundColor', [0.2 0.2 0.6]);

uicontrol(hFig, 'Style', 'listbox', ...
    'String',   {}, ...
    'Max',      2, ...
    'Min',      0, ...
    'Tag',      'lstSamples', ...
    'TooltipString', 'Click to select; Ctrl/Shift for multi-select', ...
    'Callback', @listboxCallback);

% ---- Bottom control strip ----------------------------------------
% Row A: plot scale + legend
uicontrol(hFig, 'Style', 'text', ...
    'String', 'Plot style:', 'Tag', 'lblPlotStyle', ...
    'HorizontalAlignment', 'right');
uicontrol(hFig, 'Style', 'popupmenu', ...
    'String', {'logxy', 'logx', 'logy', 'linear'}, ...
    'Tag',    'popPlotStyle', ...
    'Value',  1, 'BackgroundColor', 'w', ...
    'TooltipString', 'logxy=log Y/log X  logx=lin Y/log X  logy=log Y/lin X  linear=lin Y/lin X', ...
    'Callback', @scaleCallback);

uicontrol(hFig, 'Style', 'checkbox', ...
    'String', 'Show Legend', 'Tag', 'chkLegend', ...
    'Value',  0, 'Callback', @legendCallback);

uicontrol(hFig, 'Style', 'checkbox', ...
    'String', 'Error bars', 'Tag', 'chkErrBar', ...
    'Value',  0, ...
    'TooltipString', 'Show/hide error bars (col 3 of .dat files)', ...
    'Callback', @errBarCallback);

uicontrol(hFig, 'Style', 'checkbox', ...
    'String', 'Grid', 'Tag', 'chkGrid', ...
    'Value',  1, ...
    'TooltipString', 'Show/hide axes grid', ...
    'Callback', @gridCallback);

uicontrol(hFig, 'Style', 'text', ...
    'String', 'X:', 'Tag', 'lblXLbl', ...
    'HorizontalAlignment', 'right', ...
    'TooltipString', 'X-axis label');
uicontrol(hFig, 'Style', 'edit', ...
    'String', 'q (Å^{-1})', 'Tag', 'edtXLbl', ...
    'HorizontalAlignment', 'left', 'BackgroundColor', 'w', ...
    'TooltipString', 'X-axis label (TeX supported, e.g. q (Å^{-1}))', ...
    'Callback', @axisLabelCallback);

uicontrol(hFig, 'Style', 'text', ...
    'String', 'Y:', 'Tag', 'lblYLbl', ...
    'HorizontalAlignment', 'right', ...
    'TooltipString', 'Y-axis label');
uicontrol(hFig, 'Style', 'edit', ...
    'String', 'I(q)', 'Tag', 'edtYLbl', ...
    'HorizontalAlignment', 'left', 'BackgroundColor', 'w', ...
    'TooltipString', 'Y-axis label', ...
    'Callback', @axisLabelCallback);

uicontrol(hFig, 'Style', 'text', ...
    'String', 'Font:', 'Tag', 'lblFontSz', ...
    'HorizontalAlignment', 'right', ...
    'TooltipString', 'Axes font size (points)');
uicontrol(hFig, 'Style', 'edit', ...
    'String', '11', 'Tag', 'edtFontSz', ...
    'HorizontalAlignment', 'center', 'BackgroundColor', 'w', ...
    'TooltipString', 'Axes font size in points', ...
    'Callback', @fontSizeCallback);

% Row B: SAXS folder
uicontrol(hFig, 'Style', 'text', ...
    'String', 'SAXS folder:', 'Tag', 'lblSAXS', ...
    'HorizontalAlignment', 'left', 'FontWeight', 'bold');
uicontrol(hFig, 'Style', 'edit', ...
    'String', '', 'Tag', 'edtSAXS', ...
    'HorizontalAlignment', 'left', ...
    'Callback', @saxsFolderEditCb);
uicontrol(hFig, 'Style', 'pushbutton', ...
    'String', 'Browse', 'Tag', 'btnSAXSbrowse', ...
    'Callback', @saxsBrowseCb);

% Row C: WAXS folder
uicontrol(hFig, 'Style', 'text', ...
    'String', 'WAXS folder:', 'Tag', 'lblWAXS', ...
    'HorizontalAlignment', 'left', 'FontWeight', 'bold');
uicontrol(hFig, 'Style', 'edit', ...
    'String', '', 'Tag', 'edtWAXS', ...
    'HorizontalAlignment', 'left', ...
    'Callback', @waxsFolderEditCb);
uicontrol(hFig, 'Style', 'pushbutton', ...
    'String', 'Browse', 'Tag', 'btnWAXSbrowse', ...
    'Callback', @waxsBrowseCb);

% Row C2: PE folder (for measurements whose name starts with 'P')
uicontrol(hFig, 'Style', 'text', ...
    'String', 'PE folder:', 'Tag', 'lblPE', ...
    'HorizontalAlignment', 'left', 'FontWeight', 'bold');
uicontrol(hFig, 'Style', 'edit', ...
    'String', '', 'Tag', 'edtPE', ...
    'HorizontalAlignment', 'left', ...
    'TooltipString', 'Folder containing PE 1D .dat files (measurements starting with P)', ...
    'Callback', @peFolderEditCb);
uicontrol(hFig, 'Style', 'pushbutton', ...
    'String', 'Browse', 'Tag', 'btnPEbrowse', ...
    'Callback', @peFolderBrowseCb);

% Row D: merge parameters
uicontrol(hFig, 'Style', 'checkbox', ...
    'String', 'Merge Mode', 'Tag', 'chkMerge', ...
    'Value',  0, 'FontWeight', 'bold', ...
    'Callback', @mergeModeCallback);

uicontrol(hFig, 'Style', 'text', ...
    'String', 'q1/red (Å⁻¹):', 'Tag', 'lblQ1', ...
    'HorizontalAlignment', 'right');
uicontrol(hFig, 'Style', 'edit', ...
    'String', '0.8400', 'Tag', 'edtQ1', ...
    'BackgroundColor', [1 0.93 0.93], ...
    'Callback', @qEditCallback);

uicontrol(hFig, 'Style', 'text', ...
    'String', 'q2/blue (Å⁻¹):', 'Tag', 'lblQ2', ...
    'HorizontalAlignment', 'right');
uicontrol(hFig, 'Style', 'edit', ...
    'String', '0.8800', 'Tag', 'edtQ2', ...
    'BackgroundColor', [0.93 0.93 1], ...
    'Callback', @qEditCallback);

uicontrol(hFig, 'Style', 'text', ...
    'String', 'alpha:', 'Tag', 'lblAlpha', ...
    'HorizontalAlignment', 'right');
uicontrol(hFig, 'Style', 'edit', ...
    'String', '1.000000', 'Tag', 'edtAlpha', ...
    'BackgroundColor', 'w');

uicontrol(hFig, 'Style', 'text', ...
    'String', 'beta:', 'Tag', 'lblBeta', ...
    'HorizontalAlignment', 'right');
uicontrol(hFig, 'Style', 'edit', ...
    'String', '0.000000', 'Tag', 'edtBeta', ...
    'BackgroundColor', 'w');

uicontrol(hFig, 'Style', 'checkbox', ...
    'String', 'Fix α', 'Tag', 'chkFixAlpha', ...
    'Value',  0, ...
    'TooltipString', 'Keep alpha fixed; only solve for beta');
uicontrol(hFig, 'Style', 'checkbox', ...
    'String', 'Fix β', 'Tag', 'chkFixBeta', ...
    'Value',  0, ...
    'TooltipString', 'Keep beta fixed; only solve for alpha');

% Row E: merge buttons + output folder
uicontrol(hFig, 'Style', 'pushbutton', ...
    'String', 'Merge Single', 'Tag', 'btnMergeSingle', ...
    'FontWeight', 'bold', ...
    'TooltipString', 'Merge first selected sample and display result', ...
    'Callback', @mergeSingleCallback);

uicontrol(hFig, 'Style', 'pushbutton', ...
    'String', 'Merge Batch', 'Tag', 'btnMergeBatch', ...
    'FontWeight', 'bold', ...
    'TooltipString', 'Merge all selected samples', ...
    'Callback', @mergeBatchCallback);

uicontrol(hFig, 'Style', 'pushbutton', ...
    'String', 'Merge Two Curves', 'Tag', 'btnMergeTwoCurves', ...
    'FontWeight', 'bold', ...
    'TooltipString', 'Select any two overlapping curves in the plot to merge. q1/q2 will auto-detect the overlap; adjust if needed.', ...
    'Callback', @mergeTwoCurvesCallback);

uicontrol(hFig, 'Style', 'checkbox', ...
    'String', 'Verbose', 'Tag', 'chkVerbose', ...
    'Value',  1, ...
    'TooltipString', 'Print per-sample progress to MATLAB Command Window');

uicontrol(hFig, 'Style', 'text', ...
    'String', 'Output:', 'Tag', 'lblOutput', ...
    'HorizontalAlignment', 'left', 'FontWeight', 'bold');
uicontrol(hFig, 'Style', 'edit', ...
    'String', '', 'Tag', 'edtOutput', ...
    'HorizontalAlignment', 'left', ...
    'Callback', @outputFolderEditCb);
uicontrol(hFig, 'Style', 'pushbutton', ...
    'String', 'Browse', 'Tag', 'btnOutputBrowse', ...
    'Callback', @outputBrowseCb);

% Status bar
uicontrol(hFig, 'Style', 'text', ...
    'String', 'Ready — load a log file to begin.', ...
    'Tag',    'lblStatus', ...
    'HorizontalAlignment', 'left', ...
    'ForegroundColor', [0 0.35 0.65]);

uicontrol(hFig, 'Style', 'text', ...
    'String', 'S*: SAXS+WAXS solid lines, same colour  |  P*: PE solid line  |  Extra: dashed  |  Merged SW: thick black  |  Units: A^-1', ...
    'Tag',    'lblHint', ...
    'HorizontalAlignment', 'left', ...
    'ForegroundColor', [0.5 0.5 0.5], ...
    'FontSize', 7);

% ---- Right panel: extra files -----------------------------------
uicontrol(hFig, 'Style', 'text', ...
    'String', 'Extra Files', 'Tag', 'lblExtraTitle', ...
    'HorizontalAlignment', 'left', 'FontWeight', 'bold');
uicontrol(hFig, 'Style', 'edit', ...
    'String', '', 'Tag', 'edtExtraFolder', ...
    'HorizontalAlignment', 'left', ...
    'TooltipString', 'Folder containing .dat or .avg files to plot', ...
    'Callback', @extraFolderEditCb);
uicontrol(hFig, 'Style', 'pushbutton', ...
    'String', 'Browse', 'Tag', 'btnExtraFolderBrowse', ...
    'Callback', @extraFolderBrowseCb);
uicontrol(hFig, 'Style', 'pushbutton', ...
    'String', 'All', 'Tag', 'btnExtraAll', ...
    'TooltipString', 'Select all extra files', ...
    'Callback', @extraSelectAllCb);
uicontrol(hFig, 'Style', 'pushbutton', ...
    'String', 'None', 'Tag', 'btnExtraNone', ...
    'TooltipString', 'Deselect all extra files', ...
    'Callback', @extraSelectNoneCb);
uicontrol(hFig, 'Style', 'popupmenu', ...
    'String', {'By name', 'By date'}, ...
    'Tag',    'popExtraSort', ...
    'Value',  1, 'BackgroundColor', 'w', ...
    'TooltipString', 'Sort file list by name (default) or by modification date', ...
    'Callback', @extraSortCb);
uicontrol(hFig, 'Style', 'listbox', ...
    'String', {}, ...
    'Max', 10000, 'Min', 0, ...
    'Tag', 'lstExtraFiles', ...
    'TooltipString', 'Select .dat/.avg files to plot (Ctrl/Shift for multi-select)', ...
    'Callback', @extraListboxCb);

% ---- Initialise application data --------------------------------
D.logFilePath  = '';
D.saxsFolder   = '';
D.waxsFolder   = '';
D.peFolder     = '';   % folder for PE-type measurements (name starts with 'P')
D.outputFolder = '';
D.extraFolder  = '';   % right-panel extra files folder
D.sampleFiles  = {};   % cell array of .dat filenames from log
D.vLine1       = [];   % red xline handle
D.vLine2       = [];   % blue xline handle
D.hAxes        = hAxes; % store axes handle — avoids Tag-loss from cla reset
setappdata(hFig, 'D', D);

updateLayout(hFig);    % position all controls


%% ================================================================
%  LAYOUT  (called at startup and on resize)
%% ================================================================
function updateLayout(hFig)

figPos = get(hFig, 'Position');
FW = figPos(3);
FH = figPos(4);

LEFT_W  = 215;    % width of left sample panel
RIGHT_W = 190;    % width of right extra-files panel
BOT_H   = 220;    % height of bottom control strip (6 rows + status)
GAP     = 5;
BW      = 68;     % browse button width
ROW_H   = 22;     % control row height
ROW_SP  = 30;     % row spacing

% ---- Left panel controls ----
btnH  = 26;
topY  = FH - GAP - btnH;
lbH   = topY - BOT_H - 55 - GAP;   % listbox height

setPos('btnLoadLog',  hFig, [GAP,       topY,       120, btnH]);
setPos('btnAll',      hFig, [130,       topY,        40, btnH]);
setPos('btnNone',     hFig, [175,       topY,        38, btnH]);
setPos('lblLogFile',  hFig, [GAP,       topY-22,    206, 18]);
setPos('lblNMeas',    hFig, [GAP,       topY-40,    206, 16]);
setPos('lstSamples',  hFig, [GAP,       BOT_H+GAP,  206, lbH]);

% ---- Axes ----
D   = getappdata(hFig, 'D');
if ~isstruct(D), return; end   % guard: ResizeFcn may fire before D is stored
hAxes = D.hAxes;
YLAB_W = 48;              % left margin for Y-axis label + tick labels
XLAB_H = 52;              % bottom margin for X-axis tick labels + axis label
axX  = LEFT_W + 2*GAP + YLAB_W;
axY  = BOT_H + GAP + XLAB_H;
axW  = FW - axX - 2*GAP - RIGHT_W;
axH  = FH - axY - GAP;
if ~isempty(hAxes) && axW > 50 && axH > 50
    set(hAxes, 'Units', 'pixels', 'Position', [axX, axY, axW, axH]);
end

% ---- Bottom strip ----
% available edit field width (after labels and browse button)
LBL_W  = 90;
BW2    = 70;
eW  = FW - 2*GAP - LBL_W - BW2 - 3*GAP;   % folder edit width

% Row A (plot style + legend + error bars + grid + labels + font size)
yA = BOT_H - ROW_SP;
setPos('lblPlotStyle', hFig, [GAP,        yA,  68, ROW_H]);
setPos('popPlotStyle', hFig, [GAP+70,     yA,  75, ROW_H]);
setPos('chkLegend',    hFig, [GAP+153,    yA, 105, ROW_H]);
setPos('chkErrBar',    hFig, [GAP+262,    yA,  90, ROW_H]);
setPos('chkGrid',      hFig, [GAP+357,    yA,  52, ROW_H]);
setPos('lblXLbl',      hFig, [GAP+414,    yA,  20, ROW_H]);
setPos('edtXLbl',      hFig, [GAP+436,    yA, 140, ROW_H]);
setPos('lblYLbl',      hFig, [GAP+581,    yA,  20, ROW_H]);
setPos('edtYLbl',      hFig, [GAP+603,    yA,  80, ROW_H]);
setPos('lblFontSz',    hFig, [GAP+688,    yA,  40, ROW_H]);
setPos('edtFontSz',    hFig, [GAP+730,    yA,  44, ROW_H]);

% Row B (SAXS folder)  y = BOT_H - 2*ROW_SP
yB = BOT_H - 2*ROW_SP;
setPos('lblSAXS',       hFig, [GAP,             yB, LBL_W,  ROW_H]);
setPos('edtSAXS',       hFig, [GAP+LBL_W+GAP,   yB, eW,     ROW_H]);
setPos('btnSAXSbrowse', hFig, [FW-GAP-BW2,       yB, BW2,    ROW_H]);

% Row C (WAXS folder)  y = BOT_H - 3*ROW_SP
yC = BOT_H - 3*ROW_SP;
setPos('lblWAXS',       hFig, [GAP,             yC, LBL_W,  ROW_H]);
setPos('edtWAXS',       hFig, [GAP+LBL_W+GAP,   yC, eW,     ROW_H]);
setPos('btnWAXSbrowse', hFig, [FW-GAP-BW2,       yC, BW2,    ROW_H]);

% Row C2 (PE folder)  y = BOT_H - 4*ROW_SP
yC2 = BOT_H - 4*ROW_SP;
setPos('lblPE',       hFig, [GAP,             yC2, LBL_W,  ROW_H]);
setPos('edtPE',       hFig, [GAP+LBL_W+GAP,   yC2, eW,     ROW_H]);
setPos('btnPEbrowse', hFig, [FW-GAP-BW2,       yC2, BW2,    ROW_H]);

% Row D (merge params)  y = BOT_H - 5*ROW_SP
yD = BOT_H - 5*ROW_SP;
x = GAP;
setPos('chkMerge', hFig, [x,   yD, 105, ROW_H]); x = x + 110;
setPos('lblQ1',    hFig, [x,   yD,  90, ROW_H]); x = x + 92;
setPos('edtQ1',    hFig, [x,   yD,  72, ROW_H]); x = x + 77;
setPos('lblQ2',    hFig, [x,   yD,  90, ROW_H]); x = x + 92;
setPos('edtQ2',    hFig, [x,   yD,  72, ROW_H]); x = x + 77;
setPos('lblAlpha', hFig, [x,   yD,  48, ROW_H]); x = x + 50;
setPos('edtAlpha', hFig, [x,   yD,  82, ROW_H]); x = x + 87;
setPos('lblBeta',  hFig, [x,   yD,  38, ROW_H]); x = x + 40;
setPos('edtBeta',  hFig, [x,   yD,  82, ROW_H]); x = x + 87;
setPos('chkFixAlpha', hFig, [x,   yD,  60, ROW_H]); x = x + 65;
setPos('chkFixBeta',  hFig, [x,   yD,  55, ROW_H]);

% Row E: all three merge buttons + verbose + output  y = BOT_H - 6*ROW_SP
yE = BOT_H - 6*ROW_SP;
x  = GAP;
setPos('btnMergeSingle',    hFig, [x, yE,  92, ROW_H+4]);  x = x + 97;
setPos('btnMergeBatch',     hFig, [x, yE,  82, ROW_H+4]);  x = x + 87;
setPos('btnMergeTwoCurves', hFig, [x, yE, 112, ROW_H+4]);  x = x + 117;
setPos('chkVerbose',        hFig, [x, yE,  68, ROW_H+4]);  x = x + 73;
setPos('lblOutput',         hFig, [x, yE,  48, ROW_H+4]);  x = x + 53;
oW = FW - GAP - BW2 - GAP - x;
setPos('edtOutput',         hFig, [x,          yE, oW,  ROW_H+4]);
setPos('btnOutputBrowse',   hFig, [FW-GAP-BW2, yE, BW2, ROW_H+4]);

% Status / hint row
yS1 = BOT_H - 7*ROW_SP + 12;
yS2 = GAP + 2;
setPos('lblStatus', hFig, [GAP, yS1, FW-2*GAP, ROW_H]);
setPos('lblHint',   hFig, [GAP, yS2, FW-2*GAP, 14]);

% ---- Right panel ----
rxX = FW - GAP - RIGHT_W;
setPos('lblExtraTitle',        hFig, [rxX,             topY,     RIGHT_W-75,  btnH]);
setPos('btnExtraFolderBrowse', hFig, [rxX+RIGHT_W-70,  topY,     70,          btnH]);
setPos('edtExtraFolder',       hFig, [rxX,             topY-28,  RIGHT_W,     22]);
setPos('btnExtraAll',          hFig, [rxX,             topY-54,  40,          24]);
setPos('btnExtraNone',         hFig, [rxX+45,          topY-54,  48,          24]);
setPos('popExtraSort',         hFig, [rxX+98,          topY-54,  RIGHT_W-98,  22]);
extraLbH = max(20, topY - 54 - GAP - (BOT_H + GAP));
setPos('lstExtraFiles',        hFig, [rxX,  BOT_H+GAP, RIGHT_W,  extraLbH]);


function setPos(tag, hFig, pos)
h = findobj(hFig, 'Tag', tag);
if ~isempty(h)
    set(h, 'Units', 'pixels', 'Position', pos);
end


%% ================================================================
%  CALLBACKS
%% ================================================================

% ---- Resize ----
function resizeFcn(src, ~)
updateLayout(src);


% ---- Close ----
function closeFcn(src, ~)
delete(src);


% ---- Load Log File ----
function loadLogCallback(src, ~)
hFig = ancestor(src, 'figure');
[fn, pn] = uigetfile( ...
    {'*', 'All Files'; '*.txt;*log*', 'Log Files'}, ...
    'Select Measurement Log File');
if isnumeric(fn), return; end

logPath = fullfile(pn, fn);
D = getappdata(hFig, 'D');
D.logFilePath  = logPath;
D.saxsFolder   = fullfile(pn, 'SAXS',  'Averaged');
D.waxsFolder   = fullfile(pn, 'WAXS',  'Averaged');
D.peFolder     = fullfile(pn, 'PE',    'Averaged');
D.outputFolder = fullfile(pn, 'SWAXS', 'Merged');
setappdata(hFig, 'D', D);

set(findobj(hFig,'Tag','lblLogFile'), 'String', logPath);
set(findobj(hFig,'Tag','edtSAXS'),   'String', D.saxsFolder);
set(findobj(hFig,'Tag','edtWAXS'),   'String', D.waxsFolder);
set(findobj(hFig,'Tag','edtPE'),     'String', D.peFolder);
set(findobj(hFig,'Tag','edtOutput'), 'String', D.outputFolder);

parseLogFile(hFig, logPath);
n = numel(getappdata(hFig,'D').sampleFiles);
setStatus(hFig, sprintf('Loaded %d measurements from "%s"', n, fn));


% ---- Select All / None ----
function selectAllCallback(src, ~)
hFig = ancestor(src, 'figure');
hLst = findobj(hFig, 'Tag', 'lstSamples');
n = numel(get(hLst, 'String'));
if n == 0, return; end
set(hLst, 'Value', 1:n);
plotData(hFig);

function deselectAllCallback(src, ~)
hFig = ancestor(src, 'figure');
hLst = findobj(hFig, 'Tag', 'lstSamples');
if isempty(get(hLst,'String')), return; end
set(hLst, 'Value', []);
plotData(hFig);


% ---- Listbox selection changed ----
function listboxCallback(src, ~)
hFig = ancestor(src, 'figure');
plotData(hFig);


% ---- Plot-style popup changed ----
function scaleCallback(src, ~)
hFig = ancestor(src, 'figure');
D    = getappdata(hFig, 'D');
applyPlotStyle(hFig, D.hAxes);
setCompactLimits(hFig, D.hAxes);


% ---- Error bars checkbox ----
function errBarCallback(src, ~)
hFig = ancestor(src, 'figure');
plotData(hFig);


% ---- Grid checkbox ----
function gridCallback(src, ~)
hFig = ancestor(src, 'figure');
D    = getappdata(hFig, 'D');
applyGridSettings(hFig, D.hAxes);


% ---- Axis label edit boxes ----
function axisLabelCallback(src, ~)
hFig = ancestor(src, 'figure');
D    = getappdata(hFig, 'D');
applyAxisLabels(hFig, D.hAxes);


% ---- Font size edit box ----
function fontSizeCallback(src, ~)
hFig = ancestor(src, 'figure');
D    = getappdata(hFig, 'D');
applyFontSize(hFig, D.hAxes);


% ---- Legend checkbox ----
function legendCallback(src, ~)
hFig = ancestor(src, 'figure');
D    = getappdata(hFig, 'D');
hAx  = D.hAxes;
if get(src, 'Value')
    legend(hAx, 'show', 'Interpreter', 'none', 'Location', 'best');
else
    legend(hAx, 'hide');
end


% ---- Folder browse callbacks ----
function saxsBrowseCb(src, ~)
hFig = ancestor(src, 'figure');
D    = getappdata(hFig, 'D');
folder = uigetdir(D.saxsFolder, 'Select SAXS/Averaged folder');
if isnumeric(folder), return; end
D.saxsFolder = folder;
setappdata(hFig, 'D', D);
set(findobj(hFig,'Tag','edtSAXS'), 'String', folder);

function waxsBrowseCb(src, ~)
hFig = ancestor(src, 'figure');
D    = getappdata(hFig, 'D');
folder = uigetdir(D.waxsFolder, 'Select WAXS/Averaged folder');
if isnumeric(folder), return; end
D.waxsFolder = folder;
setappdata(hFig, 'D', D);
set(findobj(hFig,'Tag','edtWAXS'), 'String', folder);

function outputBrowseCb(src, ~)
hFig = ancestor(src, 'figure');
D    = getappdata(hFig, 'D');
folder = uigetdir(D.outputFolder, 'Select merged output folder');
if isnumeric(folder), return; end
D.outputFolder = folder;
setappdata(hFig, 'D', D);
set(findobj(hFig,'Tag','edtOutput'), 'String', folder);

function peFolderBrowseCb(src, ~)
hFig   = ancestor(src, 'figure');
D      = getappdata(hFig, 'D');
folder = uigetdir(D.peFolder, 'Select PE/Averaged folder');
if isnumeric(folder), return; end
D.peFolder = folder;
setappdata(hFig, 'D', D);
set(findobj(hFig,'Tag','edtPE'), 'String', folder);

function peFolderEditCb(src, ~)
hFig = ancestor(src, 'figure');
D    = getappdata(hFig, 'D');
D.peFolder = strtrim(get(src, 'String'));
setappdata(hFig, 'D', D);


% ---- Folder edit field callbacks ----
function saxsFolderEditCb(src, ~)
hFig = ancestor(src, 'figure');
D = getappdata(hFig, 'D');
D.saxsFolder = strtrim(get(src,'String'));
setappdata(hFig, 'D', D);

function waxsFolderEditCb(src, ~)
hFig = ancestor(src, 'figure');
D = getappdata(hFig, 'D');
D.waxsFolder = strtrim(get(src,'String'));
setappdata(hFig, 'D', D);

function outputFolderEditCb(src, ~)
hFig = ancestor(src, 'figure');
D = getappdata(hFig, 'D');
D.outputFolder = strtrim(get(src,'String'));
setappdata(hFig, 'D', D);


% ---- Extra folder browse / edit ----
function extraFolderBrowseCb(src, ~)
hFig   = ancestor(src, 'figure');
D      = getappdata(hFig, 'D');
folder = uigetdir(D.extraFolder, 'Select folder with extra .dat files');
if isnumeric(folder), return; end
D.extraFolder = folder;
setappdata(hFig, 'D', D);
set(findobj(hFig,'Tag','edtExtraFolder'), 'String', folder);
loadExtraFolder(hFig);

function extraFolderEditCb(src, ~)
hFig = ancestor(src, 'figure');
D    = getappdata(hFig, 'D');
D.extraFolder = strtrim(get(src, 'String'));
setappdata(hFig, 'D', D);
loadExtraFolder(hFig);

function extraSelectAllCb(src, ~)
hFig = ancestor(src, 'figure');
hLst = findobj(hFig, 'Tag', 'lstExtraFiles');
n = numel(get(hLst, 'String'));
if n == 0, return; end
set(hLst, 'Value', 1:n);
plotData(hFig);

function extraSelectNoneCb(src, ~)
hFig = ancestor(src, 'figure');
hLst = findobj(hFig, 'Tag', 'lstExtraFiles');
set(hLst, 'Value', []);
plotData(hFig);

function extraSortCb(src, ~)
hFig = ancestor(src, 'figure');
loadExtraFolder(hFig);   % re-scan and re-sort; clears selection

function extraListboxCb(src, ~)
hFig = ancestor(src, 'figure');
plotData(hFig);


% ---- Merge Mode toggle ----
function mergeModeCallback(src, ~)
hFig = ancestor(src, 'figure');
if get(src, 'Value')
    setDefaultQRange(hFig);
    updateMergeLines(hFig);
else
    D = getappdata(hFig, 'D');
    if ~isempty(D.vLine1) && ishandle(D.vLine1), delete(D.vLine1); end
    if ~isempty(D.vLine2) && ishandle(D.vLine2), delete(D.vLine2); end
    D.vLine1 = [];  D.vLine2 = [];
    setappdata(hFig, 'D', D);
end


% ---- q-range edit boxes ----
function qEditCallback(src, ~)
hFig = ancestor(src, 'figure');
if get(findobj(hFig,'Tag','chkMerge'), 'Value')
    updateMergeLines(hFig);
end


% ---- Merge Single ----
function mergeSingleCallback(src, ~)
hFig = ancestor(src, 'figure');
D    = getappdata(hFig, 'D');
sel  = getSelected(hFig);
if isempty(sel)
    setStatus(hFig, 'Select at least one sample first.');
    return;
end
saxsname = sel{1};
if ~isempty(saxsname) && upper(saxsname(1)) == 'P'
    setStatus(hFig, ['PE-type measurement "' saxsname '" — SAXS/WAXS merge not applicable.']);
    return;
end
waxsname = ['W' saxsname(2:end)];
sd = readDatFile(fullfile(D.saxsFolder, saxsname));
wd = readDatFile(fullfile(D.waxsFolder, waxsname));
if isempty(sd)
    setStatus(hFig, ['SAXS file not found: ' fullfile(D.saxsFolder, saxsname)]);
    return;
end
if isempty(wd)
    setStatus(hFig, ['WAXS file not found: ' fullfile(D.waxsFolder, waxsname)]);
    return;
end
fixAlpha = logical(get(findobj(hFig,'Tag','chkFixAlpha'), 'Value'));
fixBeta  = logical(get(findobj(hFig,'Tag','chkFixBeta'),  'Value'));
[alpha, beta, ok, Cp] = computeMerge(hFig, sd, wd, fixAlpha, fixBeta);
if ~ok, return; end

set(findobj(hFig,'Tag','edtAlpha'), 'String', sprintf('%.6f', alpha));
set(findobj(hFig,'Tag','edtBeta'),  'String', sprintf('%.6f', beta));

merged  = buildMergedData(hFig, sd, wd, alpha, beta, Cp);
outfile = saveMergedData(hFig, merged, saxsname, alpha, beta);
if isempty(outfile), return; end
appendMergeLog(hFig, saxsname, alpha, beta);

hAx = D.hAxes;
hold(hAx, 'on');
showErr = logical(get(findobj(hFig,'Tag','chkErrBar'), 'Value'));
plotLine(hAx, merged, '-', [0 0 0], 2.5, ['SW' saxsname(2:end)], showErr);
hold(hAx, 'off');
if get(findobj(hFig,'Tag','chkLegend'), 'Value')
    legend(hAx, 'show', 'Interpreter', 'none', 'Location', 'best');
end
setCompactLimits(hFig, hAx);
setStatus(hFig, sprintf('Merged -> %s   (alpha=%.5f, beta=%.5f)', outfile, alpha, beta));


% ---- Merge Batch ----
function mergeBatchCallback(src, ~)
hFig     = ancestor(src, 'figure');
D        = getappdata(hFig, 'D');
sel      = getSelected(hFig);
if isempty(sel)
    setStatus(hFig, 'No samples selected.');
    return;
end
verbose  = logical(get(findobj(hFig,'Tag','chkVerbose'),  'Value'));
fixAlpha = logical(get(findobj(hFig,'Tag','chkFixAlpha'), 'Value'));
fixBeta  = logical(get(findobj(hFig,'Tag','chkFixBeta'),  'Value'));
nTotal   = numel(sel);
nDone = 0;  nSkip = 0;

if verbose
    fprintf('\n--- SWAXSmerge batch: %d sample(s) ---\n', nTotal);
end

for k = 1:nTotal
    saxsname = sel{k};
    if verbose
        fprintf('[%d/%d] %s\n', k, nTotal, saxsname);
    end
    setStatus(hFig, sprintf('Batch [%d/%d]: %s', k, nTotal, saxsname));
    drawnow;

    % Skip PE-type measurements — they have no WAXS counterpart to merge
    if ~isempty(saxsname) && upper(saxsname(1)) == 'P'
        if verbose
            fprintf('         -> SKIPPED (PE-type, no SAXS/WAXS merge)\n');
        end
        nSkip = nSkip + 1;  continue;
    end

    waxsname = ['W' saxsname(2:end)];
    sd = readDatFile(fullfile(D.saxsFolder, saxsname));
    wd = readDatFile(fullfile(D.waxsFolder, waxsname));
    if isempty(sd) || isempty(wd)
        if verbose
            fprintf('         -> SKIPPED (data file not found)\n');
        end
        nSkip = nSkip + 1;  continue;
    end

    [alpha, beta, ok, Cp] = computeMerge(hFig, sd, wd, fixAlpha, fixBeta);
    if ~ok
        if verbose
            fprintf('         -> SKIPPED (merge computation failed)\n');
        end
        nSkip = nSkip + 1;  continue;
    end

    merged  = buildMergedData(hFig, sd, wd, alpha, beta, Cp);
    outfile = saveMergedData(hFig, merged, saxsname, alpha, beta);
    if ~isempty(outfile)
        appendMergeLog(hFig, saxsname, alpha, beta);
        nDone = nDone + 1;
        if verbose
            fprintf('         -> alpha=%.5f  beta=%.5f  -> %s\n', alpha, beta, outfile);
        end
    end
end

msg = sprintf('Batch complete: %d merged, %d skipped.', nDone, nSkip);
setStatus(hFig, msg);
if verbose
    fprintf('--- %s ---\n', msg);
end


% ---- Merge Two Curves in Plot ----
function mergeTwoCurvesCallback(src, ~)
hFig = ancestor(src, 'figure');
D    = getappdata(hFig, 'D');
hAx  = D.hAxes;

% Collect all data lines from the axes (skip xlines, empty lines, etc.)
kids    = get(hAx, 'Children');
names   = {};
handles = [];
for k = 1:numel(kids)
    h = kids(k);
    try
        xd = get(h, 'XData');
        yd = get(h, 'YData');
        dn = get(h, 'DisplayName');
        if numel(xd) < 3 || numel(yd) < 3 || isempty(dn), continue; end
        names{end+1}   = dn;     %#ok<AGROW>
        handles(end+1) = h;      %#ok<AGROW>
    catch
        continue;
    end
end

if numel(names) < 2
    setStatus(hFig, 'Need at least 2 curves in the plot. Display some data first.');
    return;
end

% Let user pick exactly 2 curves
[sel_idx, ok] = listdlg( ...
    'ListString',    names, ...
    'SelectionMode', 'multiple', ...
    'Name',          'Merge Two Curves', ...
    'PromptString',  {'Select exactly 2 curves to merge', '(Ctrl+click or Shift+click):'}, ...
    'ListSize',      [340, 220]);
if ~ok || numel(sel_idx) ~= 2
    setStatus(hFig, 'Please select exactly 2 curves in the dialog.');
    return;
end

n1    = names{sel_idx(1)};
n2    = names{sel_idx(2)};
data1 = extractLineData(handles(sel_idx(1)));
data2 = extractLineData(handles(sel_idx(2)));

if isempty(data1) || isempty(data2)
    setStatus(hFig, 'Could not extract data from one or both selected curves.');
    return;
end

% Determine low-q (sd) vs high-q (wd) by median q value
if median(data1(:,1)) <= median(data2(:,1))
    sd = data1;  lowname = n1;
    wd = data2;  highname = n2;
else
    sd = data2;  lowname = n2;
    wd = data1;  highname = n1;
end

% Auto-detect overlap region and update q1/q2 if needed
q_lo = max(min(sd(:,1)), min(wd(:,1)));
q_hi = min(max(sd(:,1)), max(wd(:,1)));
if q_lo < q_hi
    q1_cur = str2double(get(findobj(hFig,'Tag','edtQ1'), 'String'));
    q2_cur = str2double(get(findobj(hFig,'Tag','edtQ2'), 'String'));
    % Update if current q1/q2 are invalid or lie outside the overlap
    if isnan(q1_cur) || isnan(q2_cur) || q1_cur < q_lo || q2_cur > q_hi || q1_cur >= q2_cur
        set(findobj(hFig,'Tag','edtQ1'), 'String', sprintf('%.4f', q_lo));
        set(findobj(hFig,'Tag','edtQ2'), 'String', sprintf('%.4f', q_hi));
    end
    updateMergeLines(hFig);
else
    setStatus(hFig, sprintf('No q overlap between "%s" and "%s".', lowname, highname));
    return;
end

% Compute merge parameters
fixAlpha = logical(get(findobj(hFig,'Tag','chkFixAlpha'), 'Value'));
fixBeta  = logical(get(findobj(hFig,'Tag','chkFixBeta'),  'Value'));
[alpha, beta, ok2, Cp] = computeMerge(hFig, sd, wd, fixAlpha, fixBeta);
if ~ok2, return; end

set(findobj(hFig,'Tag','edtAlpha'), 'String', sprintf('%.6f', alpha));
set(findobj(hFig,'Tag','edtBeta'),  'String', sprintf('%.6f', beta));

merged = buildMergedData(hFig, sd, wd, alpha, beta, Cp);

% Output filename: low-q base name + _merged.dat
[~, lowbase, ~] = fileparts(lowname);
outname = [lowbase '_merged.dat'];

outfile = saveMergedTwoCurves(hFig, merged, outname, alpha, beta, lowname, highname);
if isempty(outfile), return; end

% Plot merged result as thick black line
hold(hAx, 'on');
showErr = logical(get(findobj(hFig,'Tag','chkErrBar'), 'Value'));
plotLine(hAx, merged, '-', [0 0 0], 2.5, outname, showErr);
hold(hAx, 'off');
if get(findobj(hFig,'Tag','chkLegend'), 'Value')
    legend(hAx, 'show', 'Interpreter', 'none', 'Location', 'best');
end
setCompactLimits(hFig, hAx);
setStatus(hFig, sprintf('Merged -> %s   (alpha=%.5f, beta=%.5f)', outfile, alpha, beta));


%% ================================================================
%  DATA FUNCTIONS
%% ================================================================

% ----------------------------------------------------------------
function parseLogFile(hFig, logPath)
%  Read #Z lines from the log file; extract SAXS .dat basenames.
D = getappdata(hFig, 'D');
D.sampleFiles = {};

if ~exist(logPath, 'file')
    setappdata(hFig, 'D', D);
    return;
end
fid = fopen(logPath, 'r');
if fid < 0, setappdata(hFig,'D',D); return; end
while ~feof(fid)
    line = fgetl(fid);
    if ~ischar(line) || numel(line) < 2, continue; end
    if ~strcmp(line(1:2), '#Z'),         continue; end
    rest  = strtrim(line(3:end));
    if isempty(rest), continue; end
    parts = strsplit(rest);
    if isempty(parts{1}), continue; end
    [~, base] = fileparts(parts{1});      % strip .h5 extension
    fname = [base '.dat'];
    % avoid duplicates
    if ~any(strcmp(D.sampleFiles, fname))
        D.sampleFiles{end+1} = fname;
    end
end
fclose(fid);

setappdata(hFig, 'D', D);
set(findobj(hFig,'Tag','lstSamples'), 'String', D.sampleFiles, 'Value', []);
set(findobj(hFig,'Tag','lblNMeas'),   'String', sprintf('%d measurements', numel(D.sampleFiles)));


% ----------------------------------------------------------------
function loadExtraFolder(hFig)
%  Scan D.extraFolder for *.dat and *.avg files and populate lstExtraFiles.
D    = getappdata(hFig, 'D');
hLst = findobj(hFig, 'Tag', 'lstExtraFiles');
if ~exist(D.extraFolder, 'dir')
    set(hLst, 'String', {}, 'Value', []);
    return;
end
files = [dir(fullfile(D.extraFolder, '*.dat')); ...
         dir(fullfile(D.extraFolder, '*.avg'))];
if isempty(files)
    set(hLst, 'String', {}, 'Value', []);
    setStatus(hFig, 'Extra folder: no .dat or .avg files found.');
    return;
end
sortVal = get(findobj(hFig,'Tag','popExtraSort'), 'Value');
if sortVal == 2
    % Sort by modification date (oldest first)
    [~, idx] = sort([files.datenum]);
    names = {files(idx).name};
else
    % Sort by name (default)
    names = sort({files.name});
end
set(hLst, 'String', names, 'Value', []);
setStatus(hFig, sprintf('Extra folder: %d file(s) listed (.dat/.avg).', numel(names)));


% ----------------------------------------------------------------
function data = readDatFile(filepath)
%  Read the first 3 columns (q, I, err) from a .dat file.
%  Comment lines starting with % or # are skipped.
%  Extra columns beyond 3 are ignored.
data = [];
if isempty(filepath) || ~exist(filepath, 'file'), return; end
try
    fid = fopen(filepath, 'r');
    buf = zeros(100000, 3);
    n   = 0;
    while ~feof(fid)
        line = fgetl(fid);
        if ~ischar(line), break; end
        line = strtrim(line);
        if isempty(line) || line(1) == '%' || line(1) == '#', continue; end
        vals = sscanf(line, '%f');
        if numel(vals) >= 3
            n = n + 1;
            buf(n, :) = vals(1:3)';
        end
    end
    fclose(fid);
    if n > 0
        data = buf(1:n, :);
        keep = any(data ~= 0, 2);   % drop all-zero padding rows
        data = data(keep, :);
    end
catch ME
    fprintf('SWAXSmerge readDatFile error (%s): %s\n', filepath, ME.message);
end


% ----------------------------------------------------------------
function sel = getSelected(hFig)
%  Return cell array of selected listbox filenames.
hLst = findobj(hFig, 'Tag', 'lstSamples');
items = get(hLst, 'String');
idx   = get(hLst, 'Value');
if isempty(items) || isempty(idx)
    sel = {};
else
    sel = items(idx);
end


% ----------------------------------------------------------------
function plotData(hFig)
%  Plot SAXS and WAXS for all selected samples.
%  Each sample gets one colour; SAXS and WAXS share that colour and
%  the same solid line style (they are distinguished by q range).
D   = getappdata(hFig, 'D');
hAx = D.hAxes;          % use stored handle — never broken by cla reset

cla(hAx);               % clear lines only; preserve Tag, Units, Position
set(hAx, 'Box', 'on');
applyGridSettings(hFig, hAx);
applyAxisLabels(hFig, hAx);
applyFontSize(hFig, hAx);
title(hAx,  'S*: SAXS+WAXS (same colour)  |  P*: PE only');

applyPlotStyle(hFig, hAx);

sel = getSelected(hFig);

% Get extra file selections from right panel
hLstExtra  = findobj(hFig, 'Tag', 'lstExtraFiles');
extraItems = get(hLstExtra, 'String');
extraIdx   = get(hLstExtra, 'Value');
if isempty(extraItems), extraIdx = []; end
nExtra = numel(extraIdx);

nSel = numel(sel);
if nSel == 0 && nExtra == 0, return; end

cmap    = lines(nSel + max(nExtra, 1));
showErr = logical(get(findobj(hFig,'Tag','chkErrBar'), 'Value'));
hold(hAx, 'on');

% Plot selected samples from left listbox (solid lines)
% Measurement type detected by first letter of filename:
%   'S' (or other) -> SAXS + WAXS pair from saxsFolder / waxsFolder
%   'P'            -> PE measurement from peFolder (single file)
for k = 1:nSel
    saxsname = sel{k};
    col = cmap(k,:);
    if ~isempty(saxsname) && upper(saxsname(1)) == 'P'
        % PE-type: one file in peFolder
        peFile = fullfile(D.peFolder, saxsname);
        pd = readDatFile(peFile);
        if ~isempty(pd)
            plotLine(hAx, pd, '-', col, 1.2, saxsname, showErr);
        else
            setStatus(hFig, ['PE file not found: ' peFile]);
            fprintf('SWAXSmerge: PE file not found: %s\n', peFile);
        end
    else
        % SAXS+WAXS pair
        waxsname = ['W' saxsname(2:end)];
        sd = readDatFile(fullfile(D.saxsFolder, saxsname));
        wd = readDatFile(fullfile(D.waxsFolder, waxsname));
        if ~isempty(sd)
            plotLine(hAx, sd, '-', col, 1.2, saxsname, showErr);
        end
        if ~isempty(wd)
            plotLine(hAx, wd, '-', col, 1.2, waxsname, showErr);
        end
    end
end

% Plot extra files from right panel (dashed lines, distinct colors)
for k = 1:nExtra
    fname = extraItems{extraIdx(k)};
    ed    = readDatFile(fullfile(D.extraFolder, fname));
    if ~isempty(ed)
        col = cmap(nSel + k, :);
        plotLine(hAx, ed, '--', col, 1.5, fname, showErr);
    end
end

hold(hAx, 'off');

if get(findobj(hFig,'Tag','chkLegend'), 'Value')
    legend(hAx, 'show', 'Interpreter', 'none', 'Location', 'best');
end
if get(findobj(hFig,'Tag','chkMerge'), 'Value')
    updateMergeLines(hFig);
end
setCompactLimits(hFig, hAx);


% ----------------------------------------------------------------
function setDefaultQRange(hFig)
%  Set q1 = min q of WAXS, q2 = max q of SAXS, for first selection.
D   = getappdata(hFig, 'D');
sel = getSelected(hFig);
if isempty(sel), return; end

saxsname = sel{1};
if ~isempty(saxsname) && upper(saxsname(1)) == 'P', return; end
waxsname = ['W' saxsname(2:end)];
sd = readDatFile(fullfile(D.saxsFolder, saxsname));
wd = readDatFile(fullfile(D.waxsFolder, waxsname));
if isempty(sd) || isempty(wd), return; end

gw = wd(:,2) > 0;
gs = sd(:,2) > 0;
q1 = min(wd(gw,1));  if isempty(q1)||isnan(q1), q1 = 0.84; end
q2 = max(sd(gs,1));  if isempty(q2)||isnan(q2), q2 = 0.88; end

set(findobj(hFig,'Tag','edtQ1'), 'String', sprintf('%.4f', q1));
set(findobj(hFig,'Tag','edtQ2'), 'String', sprintf('%.4f', q2));


% ----------------------------------------------------------------
function updateMergeLines(hFig)
%  Draw/refresh the red (q1) and blue (q2) vertical lines.
D   = getappdata(hFig, 'D');
hAx = D.hAxes;

if ~isempty(D.vLine1) && ishandle(D.vLine1), delete(D.vLine1); end
if ~isempty(D.vLine2) && ishandle(D.vLine2), delete(D.vLine2); end

q1 = str2double(get(findobj(hFig,'Tag','edtQ1'), 'String'));
q2 = str2double(get(findobj(hFig,'Tag','edtQ2'), 'String'));
if isnan(q1) || isnan(q2)
    D.vLine1 = [];  D.vLine2 = [];
    setappdata(hFig, 'D', D);
    return;
end

hold(hAx, 'on');
D.vLine1 = xline(hAx, q1, '-r', sprintf('q1=%.4f', q1), ...
    'LineWidth', 1.8, 'LabelVerticalAlignment', 'top', ...
    'HandleVisibility', 'off');
D.vLine2 = xline(hAx, q2, '-b', sprintf('q2=%.4f', q2), ...
    'LineWidth', 1.8, 'LabelVerticalAlignment', 'top', ...
    'HandleVisibility', 'off');
hold(hAx, 'off');
setappdata(hFig, 'D', D);


% ----------------------------------------------------------------
function [alpha, beta, ok, Cp] = computeMerge(hFig, sd, wd, fixAlpha, fixBeta)
%  Solve alpha * I_WAXS - beta = I_SAXS in the overlap region [q1, q2].
%  fixAlpha / fixBeta: when true, use the current edit-box value instead
%  of solving for that parameter.
%  Cp: 2x2 parameter covariance matrix [Var(alpha) Cov(a,b); Cov(a,b) Var(beta)]
%  used by buildMergedData for full error propagation.
alpha = 1;  beta = 0;  ok = false;  Cp = zeros(2,2);

q1 = str2double(get(findobj(hFig,'Tag','edtQ1'), 'String'));
q2 = str2double(get(findobj(hFig,'Tag','edtQ2'), 'String'));
if isnan(q1) || isnan(q2) || q1 >= q2
    setStatus(hFig, 'Invalid q range — check q1 and q2.');
    return;
end

% Read current fixed values from edit boxes (used when fixAlpha/fixBeta)
alpha_fixed = str2double(get(findobj(hFig,'Tag','edtAlpha'), 'String'));
beta_fixed  = str2double(get(findobj(hFig,'Tag','edtBeta'),  'String'));
if isnan(alpha_fixed), alpha_fixed = 1; end
if isnan(beta_fixed),  beta_fixed  = 0; end

% Both fixed — no parameter uncertainty
if fixAlpha && fixBeta
    alpha = alpha_fixed;  beta = beta_fixed;  ok = true;
    return;
end

idx_s = sd(:,1) >= q1 & sd(:,1) <= q2 & sd(:,2) > 0;
idx_w = wd(:,1) >= q1 & wd(:,1) <= q2 & wd(:,2) > 0;
q_s = sd(idx_s,1);  I_s = sd(idx_s,2);
q_w = wd(idx_w,1);  I_w = wd(idx_w,2);

if numel(q_s) < 3 || numel(q_w) < 3
    setStatus(hFig, 'Warning: fewer than 3 overlap points — widen q range.');
    return;
end

% Interpolate WAXS onto SAXS q grid
I_wi = interp1(q_w, I_w, q_s, 'linear', 'extrap');
v    = ~isnan(I_wi) & I_wi > 0;
nv   = sum(v);
if nv < 3
    setStatus(hFig, 'Warning: not enough valid overlap points.');
    return;
end

if fixAlpha
    % Alpha fixed — solve for beta only: beta = mean(alpha*I_wi - I_s)
    alpha    = alpha_fixed;
    res      = alpha .* I_wi(v) - I_s(v);
    beta     = mean(res);
    sigma2   = sum((res - beta).^2) / max(nv - 1, 1);
    Cp(2,2)  = sigma2 / nv;   % Var(beta) = sigma^2 / n
    ok       = true;
elseif fixBeta
    % Beta fixed — solve for alpha only: I_wi * alpha = I_s + beta
    beta      = beta_fixed;
    Iw        = I_wi(v);
    alpha     = Iw \ (I_s(v) + beta);
    res       = Iw .* alpha - (I_s(v) + beta);
    sigma2    = sum(res.^2) / max(nv - 1, 1);
    Cp(1,1)   = sigma2 / (Iw' * Iw);   % Var(alpha) from 1-param LS
    ok        = true;
else
    % Both free — full least-squares: [I_wi, -1]*[alpha; beta] = I_s
    A      = [I_wi(v), -ones(nv, 1)];
    p      = A \ I_s(v);
    alpha  = p(1);  beta = p(2);  ok = true;
    res    = A * p - I_s(v);
    sigma2 = sum(res.^2) / max(nv - 2, 1);
    Cp     = sigma2 * inv(A' * A);   %#ok<MINV>
end


% ----------------------------------------------------------------
function merged = buildMergedData(hFig, sd, wd, alpha, beta, Cp)
%  SAXS for q <= q1; scaled WAXS for q > q1.
%  Full error propagation for the WAXS part:
%    Var(alpha*I - beta) = (alpha*sigma_I)^2          % measurement noise
%                        + I^2*Var(alpha)              % alpha uncertainty
%                        - 2*I*Cov(alpha,beta)         % alpha-beta covariance
%                        + Var(beta)                   % beta uncertainty
%  Cp is the 2x2 parameter covariance [Var(a) Cov(a,b); Cov(a,b) Var(b)].
if nargin < 6 || isempty(Cp), Cp = zeros(2,2); end

q1 = str2double(get(findobj(hFig,'Tag','edtQ1'), 'String'));
if isnan(q1), q1 = 0; end

saxs_part      = sd(sd(:,1) <= q1, :);
waxs_raw       = wd(wd(:,1) >  q1, :);   % keep original for error calc
I_raw          = waxs_raw(:, 2);
sig_raw        = waxs_raw(:, 3);

waxs_part      = waxs_raw;
waxs_part(:,2) = alpha .* I_raw - beta;

% Full error propagation
var_meas       = (alpha .* sig_raw).^2;
var_par        = I_raw.^2 .* Cp(1,1) - 2 .* I_raw .* Cp(1,2) + Cp(2,2);
waxs_part(:,3) = sqrt(max(var_meas + var_par, 0));

merged = sortrows([saxs_part; waxs_part], 1);
merged = merged(all(~isnan(merged),2) & all(~isinf(merged),2), :);


% ----------------------------------------------------------------
function outfile = saveMergedData(hFig, merged, saxsname, alpha, beta)
%  Write merged data to OutputFolder/SW*.dat with a comment header.
D = getappdata(hFig, 'D');
outfile = '';

if ~exist(D.outputFolder, 'dir')
    [ok2, msg] = mkdir(D.outputFolder);
    if ~ok2
        setStatus(hFig, ['Cannot create output folder: ' msg]);
        return;
    end
end

outname = ['SW' saxsname(2:end)];
outfile = fullfile(D.outputFolder, outname);
fid = fopen(outfile, 'w');
if fid < 0
    setStatus(hFig, ['Cannot write: ' outfile]);
    outfile = '';
    return;
end

q1str = get(findobj(hFig,'Tag','edtQ1'), 'String');
q2str = get(findobj(hFig,'Tag','edtQ2'), 'String');
fprintf(fid, '%% Merged SAXS/WAXS data\n');
fprintf(fid, '%% SAXS file  : %s\n', saxsname);
fprintf(fid, '%% WAXS file  : %s\n', ['W' saxsname(2:end)]);
fprintf(fid, '%% Alpha (WAXS scale factor) : %.6f\n', alpha);
fprintf(fid, '%% Beta  (WAXS background)   : %.6f\n', beta);
fprintf(fid, '%% Merge q range : q1=%s  q2=%s  (A^-1)\n', q1str, q2str);
fprintf(fid, '%% Created : %s\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'));
fprintf(fid, '%%\n%% q(A^-1)           I(q)              I(q)_SE\n');
fprintf(fid, '%15.8e\t%15.8e\t%15.8e\n', merged');
fclose(fid);


% ----------------------------------------------------------------
function appendMergeLog(hFig, saxsname, alpha, beta)
%  Append one record to SWAXS_merging.txt in the output folder.
D = getappdata(hFig, 'D');
logfile = fullfile(D.outputFolder, 'SWAXS_merging.txt');
newFile = ~exist(logfile, 'file');
fid = fopen(logfile, 'a');
if fid < 0, return; end
if newFile
    fprintf(fid, '%% SAXS_file\tWAXS_file\talpha\tbeta\tq1(A^-1)\tq2(A^-1)\tDate\n');
end
q1str = get(findobj(hFig,'Tag','edtQ1'), 'String');
q2str = get(findobj(hFig,'Tag','edtQ2'), 'String');
fprintf(fid, '%s\t%s\t%.6f\t%.6f\t%s\t%s\t%s\n', ...
    saxsname, ['W' saxsname(2:end)], alpha, beta, ...
    q1str, q2str, datestr(now, 'yyyy-mm-dd HH:MM:SS'));
fclose(fid);


% ----------------------------------------------------------------
function setCompactLimits(hFig, hAx)
%  Set XLim/YLim to the plotted data range + 10% padding.
%  Padding is computed in log space for log-scale axes.
FRAC = 0.10;
kids = get(hAx, 'Children');
xAll = [];  yAll = [];
for k = 1:numel(kids)
    try
        xd = get(kids(k), 'XData');
        yd = get(kids(k), 'YData');
        xAll = [xAll, double(xd(:))'];  %#ok<AGROW>
        yAll = [yAll, double(yd(:))'];  %#ok<AGROW>
    catch
    end
end
xAll = xAll(isfinite(xAll));
yAll = yAll(isfinite(yAll));
if isempty(xAll) || isempty(yAll), return; end
xl = paddedLim(xAll, get(hAx,'XScale'), FRAC);
yl = paddedLim(yAll, get(hAx,'YScale'), FRAC);
if xl(1) < xl(2), set(hAx, 'XLim', xl); end
if yl(1) < yl(2), set(hAx, 'YLim', yl); end


function lim = paddedLim(vals, scale, frac)
%  Compute [lo, hi] with fractional padding in linear or log space.
if strcmp(scale, 'log')
    vals = vals(vals > 0);
    if isempty(vals), lim = [1e-3, 1]; return; end
    lo   = log10(min(vals));
    hi   = log10(max(vals));
    span = hi - lo;
    if span < 0.02, lo = lo - 0.5;  hi = hi + 0.5;  span = hi - lo; end
    pad  = frac * span;
    lim  = [10^(lo - pad), 10^(hi + pad)];
else
    lo   = min(vals);
    hi   = max(vals);
    span = hi - lo;
    if span < 1e-10, span = max(abs(lo) + abs(hi), 1e-6); end
    pad  = frac * span;
    lim  = [lo - pad, hi + pad];
end


% ----------------------------------------------------------------
function applyGridSettings(hFig, hAx)
%  Apply XGrid/YGrid from chkGrid checkbox.
gridOn = logical(get(findobj(hFig,'Tag','chkGrid'), 'Value'));
if gridOn
    set(hAx, 'XGrid', 'on', 'YGrid', 'on');
else
    set(hAx, 'XGrid', 'off', 'YGrid', 'off');
end


% ----------------------------------------------------------------
function applyAxisLabels(hFig, hAx)
%  Apply X/Y axis labels from edtXLbl / edtYLbl edit boxes.
xlbl = strtrim(get(findobj(hFig,'Tag','edtXLbl'), 'String'));
ylbl = strtrim(get(findobj(hFig,'Tag','edtYLbl'), 'String'));
if isempty(xlbl), xlbl = 'q (Å^{-1})'; end
if isempty(ylbl), ylbl = 'I(q)'; end
xlabel(hAx, xlbl, 'Interpreter', 'tex');
ylabel(hAx, ylbl, 'Interpreter', 'tex');


% ----------------------------------------------------------------
function applyFontSize(hFig, hAx)
%  Apply axes font size from edtFontSz edit box.
fs = str2double(get(findobj(hFig,'Tag','edtFontSz'), 'String'));
if isnan(fs) || fs < 4 || fs > 72
    fs = 11;
    set(findobj(hFig,'Tag','edtFontSz'), 'String', '11');
end
set(hAx, 'FontSize', fs);


% ----------------------------------------------------------------
function applyPlotStyle(hFig, hAx)
%  Read popPlotStyle and set XScale/YScale on hAx.
%  Options (index): 1=logxy  2=logx  3=logy  4=linear
sel = get(findobj(hFig,'Tag','popPlotStyle'), 'Value');
xsc = {'log','log','linear','linear'};
ysc = {'log','linear','log','linear'};
set(hAx, 'XScale', xsc{sel}, 'YScale', ysc{sel});


% ----------------------------------------------------------------
function plotLine(hAx, data, ls, col, lw, dname, showErr)
%  Plot or errorbar a 3-column [q, I, err] matrix onto hAx.
%  ls: line spec string (e.g. '-', '--', 'k-')
%  showErr: if true and data has a 3rd column, draw error bars.
%  The full data matrix is stored in UserData so extractLineData can
%  recover the error column even when error bars are not displayed.
if size(data, 2) < 3
    data = [data, zeros(size(data,1), 1)];   % ensure 3 columns
end
if showErr
    h = errorbar(hAx, data(:,1), data(:,2), data(:,3), ls, ...
        'Color', col, 'LineWidth', lw, 'CapSize', 0, ...
        'DisplayName', dname);
else
    h = plot(hAx, data(:,1), data(:,2), ls, ...
        'Color', col, 'LineWidth', lw, ...
        'DisplayName', dname);
end
set(h, 'UserData', data);


% ----------------------------------------------------------------
function setStatus(hFig, msg)
h = findobj(hFig, 'Tag', 'lblStatus');
if ~isempty(h)
    set(h, 'String', msg);
end
drawnow;


% ----------------------------------------------------------------
function data = extractLineData(h)
%  Extract [q, I, err] from a plotted line or errorbar handle.
%  plotLine stores the original data matrix in UserData, so errors are
%  recovered correctly even when error bars are not displayed on screen.
data = [];

% --- Primary path: UserData set by plotLine (always has 3 columns) ---
try
    ud = get(h, 'UserData');
    if isnumeric(ud) && ndims(ud) == 2 && size(ud,2) >= 2 && size(ud,1) >= 2
        if size(ud,2) < 3
            ud = [ud, zeros(size(ud,1), 1)];
        end
        data = ud(:, 1:3);
        data = data(all(isfinite(data), 2), :);
        if ~isempty(data), return; end
    end
catch
end

% --- Fallback: read directly from graphics properties ---
try
    xd = double(get(h, 'XData'));
    yd = double(get(h, 'YData'));
    xd = xd(:);
    yd = yd(:);
    if numel(xd) ~= numel(yd) || numel(xd) < 2, return; end
    try
        ed = abs(double(get(h, 'YNegativeDelta')));
        ed = ed(:);
    catch
        ed = zeros(numel(xd), 1);
    end
    if numel(ed) ~= numel(xd)
        ed = zeros(numel(xd), 1);
    end
    data = [xd, yd, ed];
    data = data(all(isfinite(data), 2), :);
catch
end


% ----------------------------------------------------------------
function outfile = saveMergedTwoCurves(hFig, merged, outname, alpha, beta, file1name, file2name)
%  Write merged data to OutputFolder/<outname> with a generalized header.
D = getappdata(hFig, 'D');
outfile = '';

if ~exist(D.outputFolder, 'dir')
    [ok2, msg] = mkdir(D.outputFolder);
    if ~ok2
        setStatus(hFig, ['Cannot create output folder: ' msg]);
        return;
    end
end

outfile = fullfile(D.outputFolder, outname);
fid = fopen(outfile, 'w');
if fid < 0
    setStatus(hFig, ['Cannot write: ' outfile]);
    outfile = '';
    return;
end

q1str = get(findobj(hFig,'Tag','edtQ1'), 'String');
q2str = get(findobj(hFig,'Tag','edtQ2'), 'String');
fprintf(fid, '%% Merged data (two curves)\n');
fprintf(fid, '%% Low-q file  : %s\n', file1name);
fprintf(fid, '%% High-q file : %s\n', file2name);
fprintf(fid, '%% Alpha (high-q scale factor) : %.6f\n', alpha);
fprintf(fid, '%% Beta  (high-q background)   : %.6f\n', beta);
fprintf(fid, '%% Merge q range : q1=%s  q2=%s  (A^-1)\n', q1str, q2str);
fprintf(fid, '%% Created : %s\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'));
fprintf(fid, '%%\n%% q(A^-1)           I(q)              I(q)_SE\n');
fprintf(fid, '%15.8e\t%15.8e\t%15.8e\n', merged');
fclose(fid);
