#GNU Octave 11.3.0에서 해당 코드를 사용할 때 변경해야 하는 부분들을 정리

## Octave 호환성 수정 사항

### 1. GUI 관련 수정 (가장 큰 변경 필요)

```matlab
%% Octave 호환 GUI 함수
function launchNF2FFGui_Octave()
    % Octave 호환 NF2FF GUI
    % Octave에서는 uitab, uitabgroup이 제한적이므로 별도 figure 사용
    
    pkg load signal;  % signal processing 패키지 로드
    
    % 메인 Figure 생성
    fig = figure('Name', 'Cylindrical NF2FF Analysis Tool', ...
                 'Position', [100, 100, 1200, 800], ...
                 'NumberTitle', 'off', ...
                 'Toolbar', 'figure');
    
    % Octave에서는 'MenuBar' 속성이 다를 수 있음
    if isOctave()
        % Octave 특정 설정
        set(fig, 'Menubar', 'figure');
    end
    
    % 앱 데이터 초기화
    app_data = struct();
    app_data.data_nf = [];
    app_data.data_ff = [];
    app_data.params = getDefaultParams();
    app_data.results = [];
    guidata(fig, app_data);
    
    % 좌측 패널 - 파라미터 설정 (uipanel 대신 일반 컨트롤 사용)
    panel_x = 0.01;
    panel_width = 0.25;
    
    % 배경 패널 (Octave 호환)
    uicontrol(fig, 'Style', 'frame', ...
              'Units', 'normalized', ...
              'Position', [panel_x, 0.01, panel_width, 0.98], ...
              'BackgroundColor', [0.94, 0.94, 0.94]);
    
    % 제목
    uicontrol(fig, 'Style', 'text', 'String', 'Parameters', ...
              'Units', 'normalized', 'Position', [panel_x+0.01, 0.94, panel_width-0.02, 0.04], ...
              'FontWeight', 'bold', 'FontSize', 12, ...
              'BackgroundColor', [0.94, 0.94, 0.94]);
    
    % 주파수 입력
    uicontrol(fig, 'Style', 'text', 'String', 'Frequency (GHz):', ...
              'Units', 'normalized', 'Position', [panel_x+0.01, 0.88, 0.12, 0.04], ...
              'HorizontalAlignment', 'left', ...
              'BackgroundColor', [0.94, 0.94, 0.94]);
    h_freq = uicontrol(fig, 'Style', 'edit', 'String', '10', ...
                       'Units', 'normalized', 'Position', [panel_x+0.13, 0.88, 0.11, 0.04], ...
                       'Tag', 'edit_freq');
    
    % 스캔 반경 입력
    uicontrol(fig, 'Style', 'text', 'String', 'Scan Radius (m):', ...
              'Units', 'normalized', 'Position', [panel_x+0.01, 0.82, 0.12, 0.04], ...
              'HorizontalAlignment', 'left', ...
              'BackgroundColor', [0.94, 0.94, 0.94]);
    h_radius = uicontrol(fig, 'Style', 'edit', 'String', '1.0', ...
                         'Units', 'normalized', 'Position', [panel_x+0.13, 0.82, 0.11, 0.04], ...
                         'Tag', 'edit_radius');
    
    % Z 범위 입력
    uicontrol(fig, 'Style', 'text', 'String', 'Z Min (m):', ...
              'Units', 'normalized', 'Position', [panel_x+0.01, 0.76, 0.12, 0.04], ...
              'HorizontalAlignment', 'left', ...
              'BackgroundColor', [0.94, 0.94, 0.94]);
    h_zmin = uicontrol(fig, 'Style', 'edit', 'String', '-0.5', ...
                       'Units', 'normalized', 'Position', [panel_x+0.13, 0.76, 0.11, 0.04], ...
                       'Tag', 'edit_zmin');
    
    uicontrol(fig, 'Style', 'text', 'String', 'Z Max (m):', ...
              'Units', 'normalized', 'Position', [panel_x+0.01, 0.70, 0.12, 0.04], ...
              'HorizontalAlignment', 'left', ...
              'BackgroundColor', [0.94, 0.94, 0.94]);
    h_zmax = uicontrol(fig, 'Style', 'edit', 'String', '0.5', ...
                       'Units', 'normalized', 'Position', [panel_x+0.13, 0.70, 0.11, 0.04], ...
                       'Tag', 'edit_zmax');
    
    % 제로 패딩 계수
    uicontrol(fig, 'Style', 'text', 'String', 'Zero Padding:', ...
              'Units', 'normalized', 'Position', [panel_x+0.01, 0.64, 0.12, 0.04], ...
              'HorizontalAlignment', 'left', ...
              'BackgroundColor', [0.94, 0.94, 0.94]);
    h_zeropad = uicontrol(fig, 'Style', 'popupmenu', ...
                          'String', {'1x', '2x', '4x', '8x'}, ...
                          'Value', 2, ...
                          'Units', 'normalized', 'Position', [panel_x+0.13, 0.64, 0.11, 0.04], ...
                          'Tag', 'popup_zeropad');
    
    % 윈도우 함수
    uicontrol(fig, 'Style', 'text', 'String', 'Window Function:', ...
              'Units', 'normalized', 'Position', [panel_x+0.01, 0.58, 0.12, 0.04], ...
              'HorizontalAlignment', 'left', ...
              'BackgroundColor', [0.94, 0.94, 0.94]);
    h_window = uicontrol(fig, 'Style', 'popupmenu', ...
                         'String', {'None', 'Hanning', 'Hamming', 'Blackman', 'Kaiser'}, ...
                         'Value', 1, ...
                         'Units', 'normalized', 'Position', [panel_x+0.13, 0.58, 0.11, 0.04], ...
                         'Tag', 'popup_window');
    
    % 프로브 유형
    uicontrol(fig, 'Style', 'text', 'String', 'Probe Type:', ...
              'Units', 'normalized', 'Position', [panel_x+0.01, 0.52, 0.12, 0.04], ...
              'HorizontalAlignment', 'left', ...
              'BackgroundColor', [0.94, 0.94, 0.94]);
    h_probe = uicontrol(fig, 'Style', 'popupmenu', ...
                        'String', {'Ideal', 'Dipole', 'Open Waveguide', 'Horn'}, ...
                        'Value', 1, ...
                        'Units', 'normalized', 'Position', [panel_x+0.13, 0.52, 0.11, 0.04], ...
                        'Tag', 'popup_probe');
    
    % 결과 표시 영역
    uicontrol(fig, 'Style', 'text', 'String', 'Results:', ...
              'Units', 'normalized', 'Position', [panel_x+0.01, 0.45, 0.23, 0.04], ...
              'HorizontalAlignment', 'left', 'FontWeight', 'bold', ...
              'BackgroundColor', [0.94, 0.94, 0.94]);
    
    h_results = uicontrol(fig, 'Style', 'listbox', ...
                          'String', {'No data loaded'}, ...
                          'Units', 'normalized', 'Position', [panel_x+0.01, 0.15, 0.23, 0.30], ...
                          'Tag', 'list_results', ...
                          'FontName', 'Monospace');  % Octave에서는 'FixedWidth' 대신 'Monospace'
    
    % 실행 버튼
    uicontrol(fig, 'Style', 'pushbutton', 'String', 'Load Data', ...
              'Units', 'normalized', 'Position', [panel_x+0.01, 0.08, 0.11, 0.05], ...
              'Callback', @loadDataCallback_Octave);
    
    uicontrol(fig, 'Style', 'pushbutton', 'String', 'Run Transform', ...
              'Units', 'normalized', 'Position', [panel_x+0.13, 0.08, 0.11, 0.05], ...
              'Callback', @runTransformCallback_Octave, ...
              'BackgroundColor', [0.3, 0.6, 0.3], ...
              'ForegroundColor', 'white');
    
    uicontrol(fig, 'Style', 'pushbutton', 'String', 'Export Report', ...
              'Units', 'normalized', 'Position', [panel_x+0.01, 0.02, 0.23, 0.05], ...
              'Callback', @exportReportCallback_Octave);
    
    % 플롯 선택 버튼 (탭 대신 버튼으로 전환)
    plot_panel_x = 0.27;
    
    uicontrol(fig, 'Style', 'pushbutton', 'String', 'Near-Field', ...
              'Units', 'normalized', 'Position', [plot_panel_x, 0.95, 0.1, 0.04], ...
              'Callback', @(s,e) switchPlot_Octave(fig, 'nf'), ...
              'Tag', 'btn_nf');
    
    uicontrol(fig, 'Style', 'pushbutton', 'String', '3D Pattern', ...
              'Units', 'normalized', 'Position', [plot_panel_x+0.11, 0.95, 0.1, 0.04], ...
              'Callback', @(s,e) switchPlot_Octave(fig, '3d'), ...
              'Tag', 'btn_3d');
    
    uicontrol(fig, 'Style', 'pushbutton', 'String', '2D Cuts', ...
              'Units', 'normalized', 'Position', [plot_panel_x+0.22, 0.95, 0.1, 0.04], ...
              'Callback', @(s,e) switchPlot_Octave(fig, '2d'), ...
              'Tag', 'btn_2d');
    
    uicontrol(fig, 'Style', 'pushbutton', 'String', 'Polar', ...
              'Units', 'normalized', 'Position', [plot_panel_x+0.33, 0.95, 0.1, 0.04], ...
              'Callback', @(s,e) switchPlot_Octave(fig, 'polar'), ...
              'Tag', 'btn_polar');
    
    % 플롯 영역
    ax_main = axes(fig, 'Position', [0.35, 0.1, 0.6, 0.8]);
    title(ax_main, 'No Data');
    
    % 핸들 저장
    handles = struct();
    handles.fig = fig;
    handles.h_freq = h_freq;
    handles.h_radius = h_radius;
    handles.h_zmin = h_zmin;
    handles.h_zmax = h_zmax;
    handles.h_zeropad = h_zeropad;
    handles.h_window = h_window;
    handles.h_probe = h_probe;
    handles.h_results = h_results;
    handles.ax_main = ax_main;
    handles.current_plot = 'nf';
    
    setappdata(fig, 'handles', handles);
    
    fprintf('NF2FF Analysis GUI (Octave) 실행됨\n');
end
```

### 2. Octave 감지 함수

```matlab
function tf = isOctave()
    % Octave 환경인지 확인
    tf = exist('OCTAVE_VERSION', 'builtin') ~= 0;
end
```

### 3. waitbar 대체 함수 (Octave 호환)

```matlab
function h = waitbar_octave(fraction, varargin)
    % Octave 호환 waitbar
    %
    % Octave에서 waitbar가 다르게 동작할 수 있으므로 대체 함수 제공
    
    persistent h_fig h_patch h_text;
    
    if nargin == 0
        fraction = 0;
    end
    
    if nargin >= 2 && ischar(varargin{1})
        msg = varargin{1};
    else
        msg = 'Please wait...';
    end
    
    % 추가 인자 처리
    name_str = 'Processing';
    for i = 1:2:length(varargin)
        if ischar(varargin{i}) && strcmpi(varargin{i}, 'Name')
            name_str = varargin{i+1};
        end
    end
    
    if isOctave()
        % Octave: 간단한 텍스트 기반 진행률 표시
        if fraction == 0
            fprintf('\n%s\n', name_str);
            fprintf('%s\n', msg);
            fprintf('[');
        elseif fraction >= 1
            fprintf(']\n완료!\n\n');
        else
            % 진행률 표시
            n_done = round(fraction * 50);
            fprintf('\r[%s%s] %3.0f%% - %s', ...
                    repmat('=', 1, n_done), ...
                    repmat(' ', 1, 50-n_done), ...
                    fraction * 100, msg);
        end
        h = [];
    else
        % MATLAB: 기본 waitbar 사용
        if isempty(h_fig) || ~ishandle(h_fig)
            h = waitbar(fraction, msg, 'Name', name_str);
            h_fig = h;
        else
            waitbar(fraction, h_fig, msg);
            h = h_fig;
        end
    end
end

function close_waitbar_octave(h)
    % waitbar 닫기 (Octave 호환)
    if ~isOctave() && ~isempty(h) && ishandle(h)
        close(h);
    end
end
```

### 4. polarplot 대체 함수 (Octave 호환)

```matlab
function h = polarplot_octave(theta, rho, varargin)
    % Octave 호환 극좌표 플롯
    %
    % Octave 구버전에서는 polarplot 대신 polar 사용
    
    if isOctave()
        % Octave: polar 함수 사용
        h = polar(theta, rho, varargin{:});
    else
        % MATLAB: polarplot 사용
        h = polarplot(theta, rho, varargin{:});
    end
end

function ax = setupPolarAxes_Octave(ax)
    % Octave 호환 극좌표 축 설정
    
    if ~isOctave()
        % MATLAB에서는 polaraxes 속성 설정
        ax.ThetaZeroLocation = 'top';
        ax.ThetaDir = 'clockwise';
    end
    % Octave에서는 polar() 함수가 자동으로 축 설정
end
```

### 5. 윈도우 함수 (Octave Signal 패키지 사용)

```matlab
function w = createWindow_Octave(window_type, n, varargin)
    % Octave 호환 윈도우 함수 생성
    %
    % Signal 패키지 필요: pkg load signal
    
    % Signal 패키지 로드 시도
    if isOctave()
        try
            pkg load signal;
        catch
            warning('Signal 패키지가 필요합니다. pkg install -forge signal');
        end
    end
    
    switch lower(window_type)
        case 'none'
            w = ones(n, 1);
        case 'hanning'
            if isOctave()
                w = hanning(n);
            else
                w = hann(n);
            end
        case 'hamming'
            w = hamming(n);
        case 'blackman'
            w = blackman(n);
        case 'kaiser'
            if nargin >= 3
                beta = varargin{1};
            else
                beta = 5;
            end
            w = kaiser(n, beta);
        case 'tukey'
            if nargin >= 3
                r = varargin{1};
            else
                r = 0.5;
            end
            if isOctave()
                w = tukeywin(n, r);
            else
                w = tukeywin(n, r);
            end
        otherwise
            warning('알 수 없는 윈도우 타입: %s. 기본값(none) 사용.', window_type);
            w = ones(n, 1);
    end
    
    w = w(:);  % 열 벡터로 변환
end
```

### 6. 베셀 함수 호환성

```matlab
function [J, dJ] = besselj_octave(n, x)
    % Octave 호환 베셀 함수 및 도함수
    %
    % Octave와 MATLAB 모두 besselj 지원
    
    J = besselj(n, x);
    
    if nargout > 1
        % 도함수 계산: J'_n(x) = 0.5 * (J_{n-1}(x) - J_{n+1}(x))
        if n == 0
            dJ = -besselj(1, x);
        else
            dJ = 0.5 * (besselj(n-1, x) - besselj(n+1, x));
        end
    end
end

function [H2, dH2] = hankel2_octave(n, x)
    % Octave 호환 제2종 한켈 함수
    %
    % H2_n(x) = J_n(x) - i*Y_n(x)
    
    J = besselj(n, x);
    Y = bessely(n, x);
    H2 = J - 1j * Y;
    
    if nargout > 1
        % 도함수
        if n == 0
            dJ = -besselj(1, x);
            dY = -bessely(1, x);
        else
            dJ = 0.5 * (besselj(n-1, x) - besselj(n+1, x));
            dY = 0.5 * (bessely(n-1, x) - bessely(n+1, x));
        end
        dH2 = dJ - 1j * dY;
    end
end
```

### 7. 파일 I/O 호환성

```matlab
function data = loadNFData_Octave(filepath)
    % Octave 호환 Near-Field 데이터 로드
    
    [~, ~, ext] = fileparts(filepath);
    
    switch lower(ext)
        case '.mat'
            data = load(filepath);
            % 구조체로 변환
            if isfield(data, 'data_nf')
                data = data.data_nf;
            else
                field_names = fieldnames(data);
                if length(field_names) == 1
                    data = data.(field_names{1});
                end
            end
            
        case '.csv'
            % Octave에서 csvread/readtable 대신 dlmread 사용
            if isOctave()
                raw_data = dlmread(filepath, ',', 1, 0);  % 헤더 스킵
            else
                raw_data = readmatrix(filepath);
            end
            
            data = struct();
            data.phi = raw_data(:, 1) * pi / 180;
            data.z = raw_data(:, 2);
            
            if size(raw_data, 2) >= 4
                data.E = raw_data(:, 3:4);
            else
                data.E = raw_data(:, 3);
            end
            
        case '.txt'
            % 텍스트 파일 로드
            if isOctave()
                raw_data = dlmread(filepath);
            else
                raw_data = readmatrix(filepath);
            end
            
            data = struct();
            data.phi = raw_data(:, 1) * pi / 180;
            data.z = raw_data(:, 2);
            data.E = raw_data(:, 3:end);
            
        otherwise
            error('지원하지 않는 파일 형식: %s', ext);
    end
    
    fprintf('데이터 로드 완료: %d 포인트\n', length(data.phi));
end

function saveData_Octave(filepath, data, varargin)
    % Octave 호환 데이터 저장
    
    [~, ~, ext] = fileparts(filepath);
    
    switch lower(ext)
        case '.mat'
            if isOctave()
                save('-mat', filepath, 'data');
            else
                save(filepath, 'data');
            end
            
        case '.csv'
            if isOctave()
                % Octave에서 CSV 저장
                fid = fopen(filepath, 'w');
                % 헤더 작성
                fprintf(fid, 'Theta_deg,Phi_deg,E_theta_mag,E_theta_phase,E_phi_mag,E_phi_phase,E_total,E_total_dB\n');
                
                % 데이터 작성
                for i = 1:length(data.theta)
                    E_theta_mag = abs(data.E_theta(i));
                    E_theta_phase = angle(data.E_theta(i)) * 180 / pi;
                    E_phi_mag = abs(data.E_phi(i));
                    E_phi_phase = angle(data.E_phi(i)) * 180 / pi;
                    E_total = sqrt(E_theta_mag^2 + E_phi_mag^2);
                    E_total_dB = 20 * log10(E_total / max(sqrt(abs(data.E_theta).^2 + abs(data.E_phi).^2)) + eps);
                    
                    fprintf(fid, '%.6f,%.6f,%.6e,%.6f,%.6e,%.6f,%.6e,%.6f\n', ...
                            data.theta(i) * 180/pi, data.phi(i) * 180/pi, ...
                            E_theta_mag, E_theta_phase, E_phi_mag, E_phi_phase, ...
                            E_total, E_total_dB);
                end
                fclose(fid);
            else
                % MATLAB 방식
                T = table(data.theta * 180/pi, data.phi * 180/pi, ...
                          abs(data.E_theta), angle(data.E_theta) * 180/pi, ...
                          abs(data.E_phi), angle(data.E_phi) * 180/pi);
                writetable(T, filepath);
            end
    end
    
    fprintf('데이터 저장 완료: %s\n', filepath);
end
```

### 8. uimenu 대체 (Octave 호환)

```matlab
function createMenus_Octave(fig)
    % Octave 호환 메뉴 생성
    
    if isOctave()
        % Octave에서 간단한 메뉴 구조
        menu_file = uimenu(fig, 'Label', '&File');
        uimenu(menu_file, 'Label', 'Load NF Data', 'Callback', @loadDataCallback_Octave);
        uimenu(menu_file, 'Label', 'Save FF Data', 'Callback', @saveDataCallback_Octave);
        uimenu(menu_file, 'Label', 'Exit', 'Callback', @(s,e) close(fig), 'Separator', 'on');
        
        menu_process = uimenu(fig, 'Label', '&Process');
        uimenu(menu_process, 'Label', 'Run NF2FF Transform', 'Callback', @runTransformCallback_Octave);
        
        menu_help = uimenu(fig, 'Label', '&Help');
        uimenu(menu_help, 'Label', 'About', 'Callback', @showAboutCallback_Octave);
    else
        % MATLAB 메뉴 (기존 코드)
        % ...
    end
end
```

### 9. inputdlg/msgbox 호환성

```matlab
function answer = inputdlg_octave(prompt, dlgtitle, dims, definput)
    % Octave 호환 입력 대화상자
    
    if isOctave()
        % Octave에서 inputdlg 지원 확인
        try
            answer = inputdlg(prompt, dlgtitle, dims, definput);
        catch
            % 대체: 콘솔 입력
            fprintf('\n=== %s ===\n', dlgtitle);
            answer = cell(size(prompt));
            for i = 1:length(prompt)
                fprintf('%s [%s]: ', prompt{i}, definput{i});
                user_input = input('', 's');
                if isempty(user_input)
                    answer{i} = definput{i};
                else
                    answer{i} = user_input;
                end
            end
        end
    else
        answer = inputdlg(prompt, dlgtitle, dims, definput);
    end
end

function msgbox_octave(msg, title, icon)
    % Octave 호환 메시지 박스
    
    if nargin < 2, title = 'Message'; end
    if nargin < 3, icon = 'none'; end
    
    if isOctave()
        try
            msgbox(msg, title);
        catch
            % 대체: 콘솔 출력
            fprintf('\n=== %s ===\n', title);
            if iscell(msg)
                for i = 1:length(msg)
                    fprintf('%s\n', msg{i});
                end
            else
                fprintf('%s\n', msg);
            end
            fprintf('================\n\n');
        end
    else
        msgbox(msg, title, icon);
    end
end

function [filename, pathname] = uigetfile_octave(filter, title)
    % Octave 호환 파일 선택 대화상자
    
    if isOctave()
        try
            [filename, pathname] = uigetfile(filter, title);
        catch
            % 대체: 콘솔 입력
            fprintf('\n%s\n', title);
            filepath = input('파일 경로를 입력하세요: ', 's');
            if isempty(filepath)
                filename = 0;
                pathname = '';
            else
                [pathname, name, ext] = fileparts(filepath);
                filename = [name, ext];
                if isempty(pathname)
                    pathname = pwd;
                end
                pathname = [pathname, filesep];
            end
        end
    else
        [filename, pathname] = uigetfile(filter, title);
    end
end
```

### 10. print/saveas 호환성

```matlab
function saveFigure_Octave(fig, filepath, format, resolution)
    % Octave 호환 Figure 저장
    %
    % 입력:
    %   fig        - Figure 핸들
    %   filepath   - 저장 경로
    %   format     - 'png', 'pdf', 'eps' 등
    %   resolution - DPI (기본값: 300)
    
    if nargin < 4, resolution = 300; end
    
    if isOctave()
        switch lower(format)
            case 'png'
                print(fig, filepath, '-dpng', sprintf('-r%d', resolution));
            case 'pdf'
                print(fig, filepath, '-dpdf');
            case 'eps'
                print(fig, filepath, '-depsc2');
            case 'svg'
                print(fig, filepath, '-dsvg');
            otherwise
                print(fig, filepath, ['-d', format]);
        end
    else
        switch lower(format)
            case 'png'
                print(fig, filepath, '-dpng', sprintf('-r%d', resolution));
            case 'pdf'
                print(fig, filepath, '-dpdf', '-fillpage');
            case 'eps'
                print(fig, filepath, '-depsc2');
            otherwise
                saveas(fig, filepath, format);
        end
    end
end
```

### 11. 주요 함수 수정 (cylindricalNF2FF)

```matlab
function data_ff = cylindricalNF2FF_Octave(data_nf, params)
    % Octave 호환 Cylindrical NF2FF 변환
    
    % Signal 패키지 로드 (필요시)
    if isOctave()
        try
            pkg load signal;
        catch
            % signal 패키지 없이 진행
        end
    end
    
    % 파라미터 추출
    freq = params.frequency;
    c = 3e8;
    lambda = c / freq;
    k = 2 * pi / lambda;
    rho = params.scan_radius;
    
    % 데이터 재구성
    phi_unique = unique(data_nf.phi);
    z_unique = unique(data_nf.z);
    n_phi = length(phi_unique);
    n_z = length(z_unique);
    
    % 복소 전계 생성
    if size(data_nf.E, 2) >= 2
        E_complex = data_nf.E(:, 1) .* exp(1j * data_nf.E(:, 2));
    else
        E_complex = data_nf.E(:, 1);
    end
    
    E_2D = reshape(E_complex, n_z, n_phi);
    
    % 윈도우 함수 적용
    if isfield(params, 'window_type') && ~strcmp(params.window_type, 'none')
        w_phi = createWindow_Octave(params.window_type, n_phi);
        w_z = createWindow_Octave(params.window_type, n_z);
        W = w_z * w_phi';
        E_2D = E_2D .* W;
    end
    
    % 제로 패딩
    if isfield(params, 'zero_padding') && params.zero_padding > 1
        n_phi_pad = n_phi * params.zero_padding;
        n_z_pad = n_z * params.zero_padding;
        E_2D_pad = zeros(n_z_pad, n_phi_pad);
        E_2D_pad(1:n_z, 1:n_phi) = E_2D;
        E_2D = E_2D_pad;
        
        % 패딩된 좌표
        delta_phi = phi_unique(2) - phi_unique(1);
        delta_z = z_unique(2) - z_unique(1);
        phi_unique = (0:n_phi_pad-1) * delta_phi;
        z_unique = z_unique(1) + (0:n_z_pad-1) * delta_z;
        n_phi = n_phi_pad;
        n_z = n_z_pad;
    end
    
    % 2D FFT (Octave와 MATLAB 모두 동일)
    E_kz_n = fft2(E_2D);
    E_kz_n = fftshift(E_kz_n);
    
    % 주파수 축 생성
    delta_z = z_unique(2) - z_unique(1);
    kz = 2 * pi * ((-n_z/2):(n_z/2-1)) / (n_z * delta_z);
    n_modes = ((-n_phi/2):(n_phi/2-1));
    
    % Far-Field 각도 설정
    n_theta = 181;
    n_phi_ff = 360;
    theta_ff = linspace(0, pi, n_theta);
    phi_ff = linspace(0, 2*pi - 2*pi/n_phi_ff, n_phi_ff);
    
    [THETA_FF, PHI_FF] = meshgrid(theta_ff, phi_ff);
    theta_vec = THETA_FF(:);
    phi_vec = PHI_FF(:);
    
    % Far-Field 계산
    E_theta_ff = zeros(size(theta_vec));
    E_phi_ff = zeros(size(theta_vec));
    
    % 진행률 표시
    fprintf('Far-Field 계산 중...\n');
    total_points = length(theta_vec);
    
    for idx = 1:total_points
        theta = theta_vec(idx);
        phi = phi_vec(idx);
        
        if mod(idx, round(total_points/10)) == 0
            fprintf('  진행률: %d%%\n', round(idx/total_points*100));
        end
        
        kz_ff = k * cos(theta);
        [~, kz_idx] = min(abs(kz - kz_ff));
        
        if abs(kz(kz_idx) - kz_ff) > abs(kz(2) - kz(1))
            continue;
        end
        
        kt = k * sin(theta);
        
        E_sum = 0;
        for n_idx = 1:length(n_modes)
            n = n_modes(n_idx);
            
            % 한켈 함수
            H2_n = besselj(n, kt * rho) - 1j * bessely(n, kt * rho);
            
            if abs(H2_n) < eps
                continue;
            end
            
            an = E_kz_n(kz_idx, n_idx) / H2_n;
            E_sum = E_sum + an * exp(1j * n * phi);
        end
        
        % 성분 분리
        E_theta_ff(idx) = E_sum * cos(theta);
        E_phi_ff(idx) = E_sum;
    end
    
    fprintf('Far-Field 계산 완료\n');
    
    % 출력 구조체
    data_ff = struct();
    data_ff.theta = theta_vec;
    data_ff.phi = phi_vec;
    data_ff.E_theta = E_theta_ff;
    data_ff.E_phi = E_phi_ff;
    data_ff.frequency = freq;
end
```

### 12. 메인 실행 함수 (Octave 버전)

```matlab
function main_octave()
    % Octave용 메인 실행 함수
    
    fprintf('\n');
    fprintf('============================================\n');
    fprintf('  Cylindrical NF2FF Analysis Tool v1.0\n');
    fprintf('  (GNU Octave Compatible Version)\n');
    fprintf('============================================\n');
    fprintf('\n');
    
    % Octave 환경 확인
    if isOctave()
        fprintf('실행 환경: GNU Octave %s\n\n', OCTAVE_VERSION);
        
        % 필요한 패키지 로드
        try
            pkg load signal;
            fprintf('Signal 패키지 로드 완료\n');
        catch
            fprintf('경고: Signal 패키지를 로드할 수 없습니다.\n');
            fprintf('설치 명령: pkg install -forge signal\n');
        end
        
        try
            pkg load io;
            fprintf('IO 패키지 로드 완료\n');
        catch
            % io 패키지는 선택사항
        end
    else
        fprintf('실행 환경: MATLAB %s\n\n', version);
    end
    
    % 실행 모드 선택
    fprintf('실행 모드를 선택하세요:\n');
    fprintf('  1. GUI 모드\n');
    fprintf('  2. 스크립트 모드 (예제 실행)\n');
    fprintf('  3. 종료\n');
    fprintf('\n');
    
    choice = input('선택 (1-3): ', 's');
    
    switch choice
        case '1'
            fprintf('GUI 모드로 시작합니다...\n');
            if isOctave()
                launchNF2FFGui_Octave();
            else
                launchNF2FFGui();
            end
            
        case '2'
            fprintf('스크립트 모드로 예제를 실행합니다...\n');
            runExampleScript_Octave();
            
        case '3'
            fprintf('프로그램을 종료합니다.\n');
            return;
            
        otherwise
            fprintf('잘못된 선택입니다. 스크립트 모드로 시작합니다...\n');
            runExampleScript_Octave();
    end
end

function runExampleScript_Octave()
    % Octave 호환 예제 스크립트
    
    fprintf('\n=== 예제 데이터 생성 ===\n');
    
    % 파라미터 설정
    params = getDefaultParams();
    params.frequency = 10e9;
    params.scan_radius = 0.5;
    params.z_range = [-0.3, 0.3];
    params.n_phi = 180;
    params.n_z = 121;
    params.window_type = 'hanning';
    params.zero_padding = 2;
    
    % 시뮬레이션 데이터 생성
    fprintf('시뮬레이션 데이터 생성 중...\n');
    data_nf = generateSimulatedNFData(params);
    
    % NF2FF 변환
    fprintf('\n=== NF2FF 변환 수행 ===\n');
    if isOctave()
        data_ff = cylindricalNF2FF_Octave(data_nf, params);
    else
        data_ff = cylindricalNF2FF(data_nf, params);
    end
    
    % 안테나 파라미터 계산
    fprintf('\n=== 안테나 파라미터 계산 ===\n');
    directivity = calculateDirectivity(data_ff);
    [hpbw_E, ~] = calculateBeamwidth(data_ff, 0);
    [hpbw_H, ~] = calculateBeamwidth(data_ff, pi/2);
    [sll_E, ~] = calculateSidelobeLevel(data_ff, 0);
    [sll_H, ~] = calculateSidelobeLevel(data_ff, pi/2);
    
    fprintf('\n결과:\n');
    fprintf('  지향성: %.2f dBi\n', directivity);
    fprintf('  E-plane HPBW: %.2f°\n', hpbw_E * 180 / pi);
    fprintf('  H-plane HPBW: %.2f°\n', hpbw_H * 180 / pi);
    fprintf('  E-plane SLL: %.2f dB\n', sll_E);
    fprintf('  H-plane SLL: %.2f dB\n', sll_H);
    
    % 결과 시각화
    fprintf('\n=== 결과 시각화 ===\n');
    
    figure('Name', 'NF2FF Results', 'Position', [50, 50, 1000, 800]);
    
    % Near-Field
    subplot(2, 2, 1);
    phi_unique = unique(data_nf.phi);
    z_unique = unique(data_nf.z);
    n_phi = length(phi_unique);
    n_z = length(z_unique);
    E_amp_dB = 20 * log10(data_nf.E(:,1) / max(data_nf.E(:,1)) + eps);
    E_2D = reshape(E_amp_dB, n_z, n_phi);
    imagesc(phi_unique * 180/pi, z_unique * 1000, E_2D);
    xlabel('Phi (degrees)');
    ylabel('Z (mm)');
    title('Near-Field Amplitude (dB)');
    colorbar;
    caxis([-40, 0]);
    axis xy;
    
    % 3D Pattern
    subplot(2, 2, 2);
    theta_unique = unique(data_ff.theta);
    phi_unique_ff = unique(data_ff.phi);
    n_theta = length(theta_unique);
    n_phi_ff = length(phi_unique_ff);
    
    E_total = sqrt(abs(data_ff.E_theta).^2 + abs(data_ff.E_phi).^2);
    E_total_dB = 20 * log10(E_total / max(E_total) + eps);
    E_2D_ff = reshape(E_total_dB, n_phi_ff, n_theta)';
    
    [PHI, THETA] = meshgrid(phi_unique_ff, theta_unique);
    R = E_2D_ff + 40;
    R(R < 0) = 0;
    R = R / 40;
    
    X = R .* sin(THETA) .* cos(PHI);
    Y = R .* sin(THETA) .* sin(PHI);
    Z = R .* cos(THETA);
    
    surf(X, Y, Z, E_2D_ff, 'EdgeColor', 'none');
    title('3D Pattern');
    axis equal;
    view(45, 30);
    colorbar;
    
    % E-plane cut
    subplot(2, 2, 3);
    [~, idx_E] = min(abs(phi_unique_ff));
    E_cut_E = E_2D_ff(:, idx_E);
    plot(theta_unique * 180/pi, E_cut_E, 'b-', 'LineWidth', 2);
    xlabel('Theta (degrees)');
    ylabel('Pattern (dB)');
    title('E-plane');
    xlim([0, 180]);
    ylim([-40, 0]);
    grid on;
    
    % H-plane cut
    subplot(2, 2, 4);
    [~, idx_H] = min(abs(phi_unique_ff - pi/2));
    E_cut_H = E_2D_ff(:, idx_H);
    plot(theta_unique * 180/pi, E_cut_H, 'r-', 'LineWidth', 2);
    xlabel('Theta (degrees)');
    ylabel('Pattern (dB)');
    title('H-plane');
    xlim([0, 180]);
    ylim([-40, 0]);
    grid on;
    
    fprintf('\n예제 실행 완료!\n');
end
```

---

## 요약: Octave 호환성을 위한 주요 변경 사항

| 항목 | MATLAB | Octave | 변경 방법 |
|------|--------|--------|-----------|
| **패키지** | 기본 내장 | `pkg load signal` | 시작 시 패키지 로드 |
| **uitabgroup/uitab** | 지원 | 제한적 | 버튼으로 탭 전환 구현 |
| **polarplot** | 지원 | `polar` 사용 | 조건부 함수 호출 |
| **readtable/writetable** | 지원 | 미지원 | `dlmread/fprintf` 사용 |
| **hann** | `hann()` | `hanning()` | 조건부 함수 호출 |
| **FontName** | 'FixedWidth' | 'Monospace' | 조건부 설정 |
| **waitbar** | GUI | 제한적 | 텍스트 기반 대체 |
| **msgbox/inputdlg** | 완전 지원 | 부분 지원 | 콘솔 입력 대체 |

Octave에서 실행하려면 `main_octave()` 함수를 호출하시면 됩니다. 추가 질문이 있으시면 말씀해 주세요!