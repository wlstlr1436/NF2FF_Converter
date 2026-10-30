# Near-Field to Far-Field 변환 MATLAB 코드

```matlab
% NF2FFConverter.m
% Near-Field 데이터를 Far-Field 데이터로 변환하는 클래스
% GNU Octave 11.3.0 호환
%
% 사용 예시:
%   converter = NF2FFConverter(data_nf, frequency);
%   data_ff = converter.transformCylindricalFFT(theta_range, phi_range, 'hamming');
%   converter.plotThetaCut(data_ff, 0, true, true);

classdef NF2FFConverter < handle
    
    properties
        data_nf         % Near-Field 측정 데이터
        frequency       % 주파수 (Hz)
        lambda          % 파장 (m)
        k0              % 파수 (rad/m)
        c = 299792458   % 빛의 속도 (m/s)
    end
    
    methods
        
        %% 생성자
        function obj = NF2FFConverter(data_nf, frequency)
            % NF2FFConverter 생성자
            %
            % 입력:
            %   data_nf   - Near-Field 측정 데이터 (struct)
            %   frequency - 측정 주파수 (Hz)
            
            if nargin < 2
                error('Near-Field 데이터와 주파수를 입력해 주세요.');
            end
            
            obj.data_nf = data_nf;
            obj.frequency = frequency;
            obj.lambda = obj.c / frequency;
            obj.k0 = 2 * pi / obj.lambda;
        end
        
        %% 원통형 좌표계 변환 (수동 계산)
        function data_nf2ff = transformCylindricalManual(obj, theta_range, phi_range, window)
            % 원통형 좌표계에서 Near-Field를 Far-Field로 변환 (수동 계산 방식)
            %
            % 입력:
            %   theta_range - theta 각도 범위 (rad)
            %   phi_range   - phi 각도 범위 (rad)
            %   window      - 윈도우 함수 ('none', 'tukey', 'hamming')
            %
            % 출력:
            %   data_nf2ff  - 변환된 Far-Field 데이터 (struct)
            
            if nargin < 4
                window = 'none';
            end
            
            % Hankel 함수 및 도함수 정의
            H = @(nu, Z) besselh(nu, 2, Z);
            dH = @(nu, Z) 0.5 * (besselh(nu-1, 2, Z) - besselh(nu+1, 2, Z));
            
            Ez = obj.data_nf.E(:, 3);
            Ephi = obj.data_nf.E(:, 2);
            
            r0 = mean(obj.data_nf.r) - 0.15;
            M = numel(unique(obj.data_nf.z));
            N = length(obj.data_nf.phi) / M;
            
            delta_z = (max(obj.data_nf.z) - min(obj.data_nf.z)) / (M - 1);
            
            kz = obj.k0 * cos(theta_range);
            delta_kz = repelem(2 * pi / (M * delta_z), length(kz));
            
            % 윈도우 함수 적용
            W = obj.applyWindow(window, N, M);
            W_vec = reshape(W, [], 1);
            
            n = -N/2 : N/2-1;
            a = zeros(N, length(kz));
            b = zeros(N, length(kz));
            
            for n_iter = 1:N
                for m_idx = 1:length(kz)
                    alpha = sqrt(obj.k0^2 - kz(m_idx)^2);
                    
                    exp_term = exp(-1j * n(n_iter) * obj.data_nf.phi + 1j * kz(m_idx) * obj.data_nf.z);
                    
                    b(n_iter, m_idx) = 1 / (alpha/obj.k0 * H(n(n_iter), alpha*r0) * delta_kz(m_idx)) * ...
                        (Ez .* W_vec)' * exp_term;
                    
                    a(n_iter, m_idx) = 1 / (alpha * dH(n(n_iter), alpha*r0) * delta_kz(m_idx)) * ...
                        (b(n_iter, m_idx) * n(n_iter) * kz(m_idx) / (obj.k0*r0) * ...
                        H(n(n_iter), alpha*r0) * delta_kz(m_idx) - ...
                        (Ephi .* W_vec)' * exp_term);
                end
            end
            
            r = 100;
            C = -2 * obj.k0 * exp(-1j * obj.k0 * r) / r;
            
            Etheta_ff = zeros(length(phi_range), length(kz));
            Ephi_ff = zeros(length(phi_range), length(kz));
            Eabs_ff = zeros(length(phi_range), length(kz));
            
            for n_iter = 1:length(phi_range)
                for m_idx = 1:length(kz)
                    alpha = sqrt(obj.k0^2 - kz(m_idx)^2);
                    
                    exp_phi = exp(1j * n * phi_range(n_iter))';
                    
                    Etheta_ff(n_iter, m_idx) = 1j * alpha * C * (1j.^n .* b(:, m_idx)') * exp_phi;
                    Ephi_ff(n_iter, m_idx) = alpha * C * (1j.^n .* a(:, m_idx)') * exp_phi;
                    Eabs_ff(n_iter, m_idx) = abs(sqrt(Etheta_ff(n_iter, m_idx)^2 + Ephi_ff(n_iter, m_idx)^2));
                end
            end
            
            % 데이터 재배열
            half_idx = length(phi_range) / 2;
            Etheta_ff = [Etheta_ff(half_idx+1:end, :); Etheta_ff(1:half_idx, :)];
            Ephi_ff = [Ephi_ff(half_idx+1:end, :); Ephi_ff(1:half_idx, :)];
            Eabs_ff = [Eabs_ff(half_idx+1:end, :); Eabs_ff(1:half_idx, :)];
            
            % 출력 구조체 생성
            [t_grid, p_grid] = meshgrid(acos(kz / obj.k0), phi_range);
            s = numel(Etheta_ff);
            
            data_nf2ff.theta = reshape(t_grid, s, 1);
            data_nf2ff.phi = reshape(p_grid, s, 1);
            data_nf2ff.Etheta = reshape(Etheta_ff, s, 1);
            data_nf2ff.Ephi = reshape(Ephi_ff, s, 1);
            data_nf2ff.Eabs = reshape(Eabs_ff, s, 1);
        end
        
        %% 원통형 좌표계 변환 (FFT 방식)
        function data_nf2ff = transformCylindricalFFT(obj, theta_range, phi_range, window)
            % 원통형 좌표계에서 Near-Field를 Far-Field로 변환 (FFT 방식)
            %
            % 입력:
            %   theta_range - theta 각도 범위 (rad)
            %   phi_range   - phi 각도 범위 (rad)
            %   window      - 윈도우 함수 ('none', 'tukey', 'hamming')
            %
            % 출력:
            %   data_nf2ff  - 변환된 Far-Field 데이터 (struct)
            
            if nargin < 4
                window = 'none';
            end
            
            % Hankel 함수 및 도함수 정의
            H = @(nu, Z) besselh(nu, 2, Z);
            dH = @(nu, Z) 0.5 * (besselh(nu-1, 2, Z) - besselh(nu+1, 2, Z));
            
            r0 = mean(obj.data_nf.r);
            M = numel(unique(obj.data_nf.z));
            N = length(obj.data_nf.phi) / M;
            delta_z = (max(obj.data_nf.z) - min(obj.data_nf.z)) / (M - 1);
            delta_phi = 2 * pi / N;
            
            n = -N/2 : (N/2-1);
            m = -M/2 : (M/2-1);
            delta_kz = 2 * pi / (M * delta_z);
            kz = m * delta_kz;
            
            [k_grid, n_grid] = meshgrid(kz, n);
            
            alpha_grid = sqrt(obj.k0^2 - k_grid.^2);
            
            h = 1 / (obj.k0 * r0) * n_grid .* k_grid .* H(n_grid, alpha_grid * r0);
            dh = -dH(n_grid, alpha_grid * r0);
            h2 = 1 / obj.k0 * alpha_grid .* H(n_grid, alpha_grid * r0);
            
            Ephi_mat = reshape(obj.data_nf.E(:, 2), N, M);
            Ez_mat = reshape(obj.data_nf.E(:, 3), N, M);
            
            % 윈도우 함수 적용
            W = obj.applyWindow(window, N, M);
            
            % FFT 기반 계산
            Ez_fft = fftshift(fft(ifftshift(ifft(Ez_mat .* W, [], 1), 1), [], 2), 2);
            Ephi_fft = fftshift(fft(ifftshift(ifft(Ephi_mat .* W, [], 1), 1), [], 2), 2);
            
            b = 1 ./ (h2 .* delta_kz) .* Ez_fft;
            a = 1 ./ (dh .* delta_kz) .* (b .* h .* delta_kz - Ephi_fft);
            
            % 구형 좌표계로 보간
            [theta_grid, n_grid_spherical] = meshgrid(theta_range, n);
            kz_grid_spherical = obj.k0 * cos(theta_grid);
            
            a_ff = interp2(n_grid', k_grid', a', n_grid_spherical', kz_grid_spherical', 'spline')';
            b_ff = interp2(n_grid', k_grid', b', n_grid_spherical', kz_grid_spherical', 'spline')';
            
            r = 100;
            C = -2 * obj.k0 * exp(-1j * obj.k0 * r) / r;
            alpha_spherical = sqrt(obj.k0^2 - kz_grid_spherical.^2);
            
            Etheta_ff = fft(1j * C * alpha_spherical .* 1j.^n_grid_spherical .* b_ff);
            Ephi_ff = fft(C * alpha_spherical .* 1j.^n_grid_spherical .* a_ff);
            Eabs_ff = abs(sqrt(Etheta_ff.^2 + Ephi_ff.^2));
            
            % 출력 구조체 생성
            p = N;
            t = length(theta_range);
            s = p * t;
            
            data_nf2ff.theta = reshape(theta_grid, s, 1);
            data_nf2ff.phi = reshape(delta_phi * (n_grid_spherical + abs(min(n_grid_spherical))), s, 1);
            data_nf2ff.Etheta = reshape(Etheta_ff, s, 1);
            data_nf2ff.Ephi = reshape(Ephi_ff, s, 1);
            data_nf2ff.Eabs = reshape(Eabs_ff, s, 1);
        end
        
        %% 구형 좌표계 변환 (수동 계산)
        function data_nf2ff = transformSphericalManual(obj, theta_range, phi_range)
            % 구형 좌표계에서 Near-Field를 Far-Field로 변환 (수동 계산 방식)
            %
            % 입력:
            %   theta_range - theta 각도 범위 (rad)
            %   phi_range   - phi 각도 범위 (rad)
            %
            % 출력:
            %   data_nf2ff  - 변환된 Far-Field 데이터 (struct)
            
            r0 = 2/3 * mean(obj.data_nf.r);
            A = mean(obj.data_nf.r);
            
            theta = obj.data_nf.theta;
            phi = obj.data_nf.phi;
            Etheta_nf = obj.data_nf.E(:, 2);
            Ephi_nf = obj.data_nf.E(:, 3);
            
            unique_theta = unique(round(obj.data_nf.theta, 2));
            unique_phi = unique(round(obj.data_nf.phi, 2));
            delta_theta = diff(unique_theta);
            delta_theta = delta_theta(1);
            delta_phi = diff(unique_phi);
            delta_phi = delta_phi(1);
            
            [theta_ff_grid, phi_ff_grid] = meshgrid(theta_range, phi_range);
            theta_ff = reshape(theta_ff_grid, numel(theta_ff_grid), 1);
            phi_ff = reshape(phi_ff_grid, numel(phi_ff_grid), 1);
            r_ff = 10;
            
            N_max = round(obj.k0 * r0 + 5);
            
            Etheta_ff = zeros(size(theta_ff));
            Ephi_ff = zeros(size(phi_ff));
            
            fprintf('구형 좌표계 변환 진행 중...\n');
            
            for s = 1:2
                for n = 1:N_max
                    M_range = -n:n;
                    M_mat = repmat(M_range, length(theta), 1);
                    
                    [~, ftheta, fphi, Y] = obj.sphericalVectorWaveFunction(s, M_mat, n, A, theta, phi);
                    
                    ftheta_t = conj(ftheta) .* sin(theta);
                    fphi_t = conj(fphi) .* sin(theta);
                    
                    q = (1 ./ Y .* (Etheta_nf' * ftheta_t + Ephi_nf' * fphi_t))' * delta_theta * delta_phi;
                    
                    M_mat_ff = repmat(M_range, length(theta_ff), 1);
                    [xtheta, xphi] = obj.sphericalVectorWaveFunctionFarField(s, M_mat_ff, n, r_ff, theta_ff, phi_ff);
                    
                    Etheta_ff = Etheta_ff + sum(repmat(q, 1, length(theta_ff))' .* xtheta, 2);
                    Ephi_ff = Ephi_ff + sum(repmat(q, 1, length(theta_ff))' .* xphi, 2);
                    
                    fprintf('s=%d, n=%d/%d 완료\n', s, n, N_max);
                end
            end
            
            Eabs_ff = abs(sqrt(Etheta_ff.^2 + Ephi_ff.^2));
            
            % 출력 구조체 생성
            s_total = numel(Etheta_ff);
            
            data_nf2ff.theta = theta_ff;
            data_nf2ff.phi = phi_ff;
            data_nf2ff.Etheta = Etheta_ff;
            data_nf2ff.Ephi = Ephi_ff;
            data_nf2ff.Eabs = Eabs_ff;
        end
        
        %% Theta 컷 플롯
        function plotThetaCut(obj, data_nf2ff, theta, normalize, use_dB)
            % 특정 theta 각도에서의 패턴 컷 플롯
            %
            % 입력:
            %   data_nf2ff - Far-Field 데이터 (struct)
            %   theta      - 플롯할 theta 각도 (rad)
            %   normalize  - 정규화 여부 (true/false)
            %   use_dB     - dB 스케일 사용 여부 (true/false)
            
            if nargin < 4
                normalize = true;
            end
            if nargin < 5
                use_dB = true;
            end
            
            tol = 1e-6;
            idx = find(abs(data_nf2ff.theta - theta) < tol);
            
            if isempty(idx)
                [~, idx] = min(abs(data_nf2ff.theta - theta));
                warning('정확한 theta 값을 찾을 수 없어 가장 가까운 값을 사용합니다.');
            end
            
            phi_cut = data_nf2ff.phi(idx);
            Eabs_cut = data_nf2ff.Eabs(idx);
            
            if normalize
                Eabs_cut = Eabs_cut / max(abs(Eabs_cut));
            end
            
            if use_dB
                Eabs_plot = 20 * log10(abs(Eabs_cut) + eps);
                ylabel_str = '크기 (dB)';
            else
                Eabs_plot = abs(Eabs_cut);
                ylabel_str = '크기 (선형)';
            end
            
            [phi_sorted, sort_idx] = sort(phi_cut);
            Eabs_sorted = Eabs_plot(sort_idx);
            
            figure();
            plot(phi_sorted * 180 / pi, Eabs_sorted, 'b-', 'LineWidth', 1.5);
            xlabel('Phi (도)');
            ylabel(ylabel_str);
            title(sprintf('Theta = %.1f도 컷 패턴', theta * 180 / pi));
            xlim([0 360]);
            grid on;
        end
        
        %% Phi 컷 플롯
        function plotPhiCut(obj, data_nf2ff, phi, normalize, use_dB)
            % 특정 phi 각도에서의 패턴 컷 플롯
            %
            % 입력:
            %   data_nf2ff - Far-Field 데이터 (struct)
            %   phi        - 플롯할 phi 각도 (rad)
            %   normalize  - 정규화 여부 (true/false)
            %   use_dB     - dB 스케일 사용 여부 (true/false)
            
            if nargin < 4
                normalize = true;
            end
            if nargin < 5
                use_dB = true;
            end
            
            tol = 1e-6;
            idx = find(abs(data_nf2ff.phi - phi) < tol);
            
            if isempty(idx)
                [~, idx] = min(abs(data_nf2ff.phi - phi));
                warning('정확한 phi 값을 찾을 수 없어 가장 가까운 값을 사용합니다.');
            end
            
            theta_cut = data_nf2ff.theta(idx);
            Eabs_cut = data_nf2ff.Eabs(idx);
            
            if normalize
                Eabs_cut = Eabs_cut / max(abs(Eabs_cut));
            end
            
            if use_dB
                Eabs_plot = 20 * log10(abs(Eabs_cut) + eps);
                ylabel_str = '크기 (dB)';
            else
                Eabs_plot = abs(Eabs_cut);
                ylabel_str = '크기 (선형)';
            end
            
            [theta_sorted, sort_idx] = sort(theta_cut);
            Eabs_sorted = Eabs_plot(sort_idx);
            
            figure();
            plot(theta_sorted * 180 / pi, Eabs_sorted, 'r-', 'LineWidth', 1.5);
            xlabel('Theta (도)');
            ylabel(ylabel_str);
            title(sprintf('Phi = %.1f도 컷 패턴', phi * 180 / pi));
            xlim([0 180]);
            grid on;
        end
        
        %% 차이 플롯 (Theta 컷, 원통형)
        function plotDiffThetaCutCylindrical(obj, data_nf2ff, data_ff, theta)
            % Far-Field 참조 데이터와 NF2FF 변환 결과의 차이를 플롯
            %
            % 입력:
            %   data_nf2ff - NF2FF 변환 결과 (struct)
            %   data_ff    - Far-Field 참조 데이터 (struct)
            %   theta      - 비교할 theta 각도 (rad)
            
            phi_range = unique(data_nf2ff.phi);
            
            % Far-Field 참조 데이터에서 해당 theta 컷 추출
            idx_ff = find(data_ff.theta == theta & ...
                ismember(round(data_ff.phi * 180 / pi, 0), round(phi_range * 180 / pi, 0)));
            ff_cut_angles = data_ff.phi(idx_ff);
            ff_cut = data_ff.Eabs(idx_ff) / max(data_ff.Eabs);
            
            % NF2FF 변환 결과에서 해당 theta 컷 추출
            tol = 1e-6;
            idx_nf2ff = find(abs(data_nf2ff.theta - theta) < tol);
            nf2ff_cut_angles = data_nf2ff.phi(idx_nf2ff);
            maxValue = max(max(data_nf2ff.Eabs(idx_nf2ff)));
            nf2ff_cut = data_nf2ff.Eabs(idx_nf2ff) / maxValue;
            
            figure();
            plot(nf2ff_cut_angles * 180 / pi, 20 * log10(abs(ff_cut - nf2ff_cut)), 'b-', 'LineWidth', 1.5);
            hold on;
            xlabel('Phi (도)');
            ylabel('차이 (dB)');
            title(sprintf('Theta = %.1f도에서 FF와 NF2FF 차이', theta * 180 / pi));
            xlim([0 360]);
            grid on;
        end
        
        %% 3D 패턴 플롯
        function plot3DPattern(obj, data_nf2ff, normalize, use_dB)
            % 3D 방사 패턴 플롯
            %
            % 입력:
            %   data_nf2ff - Far-Field 데이터 (struct)
            %   normalize  - 정규화 여부 (true/false)
            %   use_dB     - dB 스케일 사용 여부 (true/false)
            
            if nargin < 3
                normalize = true;
            end
            if nargin < 4
                use_dB = false;
            end
            
            theta_unique = unique(data_nf2ff.theta);
            phi_unique = unique(data_nf2ff.phi);
            
            [Theta_grid, Phi_grid] = meshgrid(theta_unique, phi_unique);
            
            Eabs_grid = zeros(size(Theta_grid));
            
            for i = 1:length(phi_unique)
                for j = 1:length(theta_unique)
                    idx = find(abs(data_nf2ff.theta - theta_unique(j)) < 1e-6 & ...
                              abs(data_nf2ff.phi - phi_unique(i)) < 1e-6);
                    if ~isempty(idx)
                        Eabs_grid(i, j) = abs(data_nf2ff.Eabs(idx(1)));
                    end
                end
            end
            
            if normalize
                Eabs_grid = Eabs_grid / max(Eabs_grid(:));
            end
            
            if use_dB
                Eabs_grid = 20 * log10(Eabs_grid + eps);
                Eabs_grid(Eabs_grid < -40) = -40;
                R = Eabs_grid + 40;
            else
                R = Eabs_grid;
            end
            
            X = R .* sin(Theta_grid) .* cos(Phi_grid);
            Y = R .* sin(Theta_grid) .* sin(Phi_grid);
            Z = R .* cos(Theta_grid);
            
            figure();
            surf(X, Y, Z, Eabs_grid, 'EdgeColor', 'none');
            colormap('jet');
            colorbar;
            xlabel('X');
            ylabel('Y');
            zlabel('Z');
            title('3D 방사 패턴');
            axis equal;
            view(45, 30);
        end
        
        %% 2D 등고선 플롯
        function plot2DContour(obj, data_nf2ff, normalize, use_dB)
            % 2D 등고선 패턴 플롯
            %
            % 입력:
            %   data_nf2ff - Far-Field 데이터 (struct)
            %   normalize  - 정규화 여부 (true/false)
            %   use_dB     - dB 스케일 사용 여부 (true/false)
            
            if nargin < 3
                normalize = true;
            end
            if nargin < 4
                use_dB = true;
            end
            
            theta_unique = unique(data_nf2ff.theta);
            phi_unique = unique(data_nf2ff.phi);
            
            [Theta_grid, Phi_grid] = meshgrid(theta_unique, phi_unique);
            
            Eabs_grid = zeros(size(Theta_grid));
            
            for i = 1:length(phi_unique)
                for j = 1:length(theta_unique)
                    idx = find(abs(data_nf2ff.theta - theta_unique(j)) < 1e-6 & ...
                              abs(data_nf2ff.phi - phi_unique(i)) < 1e-6);
                    if ~isempty(idx)
                        Eabs_grid(i, j) = abs(data_nf2ff.Eabs(idx(1)));
                    end
                end
            end
            
            if normalize
                Eabs_grid = Eabs_grid / max(Eabs_grid(:));
            end
            
            if use_dB
                Eabs_grid = 20 * log10(Eabs_grid + eps);
            end
            
            figure();
            contourf(Theta_grid * 180 / pi, Phi_grid * 180 / pi, Eabs_grid, 20);
            colormap('jet');
            colorbar;
            xlabel('Theta (도)');
            ylabel('Phi (도)');
            title('2D 등고선 패턴');
        end
        
    end
    
    methods (Access = private)
        
        %% 윈도우 함수 적용
        function W = applyWindow(obj, window_type, Lphi, Lz)
            % 윈도우 함수 생성
            %
            % 입력:
            %   window_type - 윈도우 종류 ('none', 'tukey', 'hamming')
            %   Lphi        - phi 방향 길이
            %   Lz          - z 방향 길이
            %
            % 출력:
            %   W           - 2D 윈도우 행렬
            
            switch lower(window_type)
                case 'none'
                    w_phi = ones(Lphi, 1);
                    w_z = ones(Lz, 1);
                case 'tukey'
                    w_phi = obj.tukeyWindow(Lphi, 0.3);
                    w_z = obj.tukeyWindow(Lz, 0.3);
                case 'hamming'
                    w_phi = obj.hammingWindow(Lphi);
                    w_z = obj.hammingWindow(Lz);
                otherwise
                    error('유효하지 않은 윈도우 함수입니다. ''none'', ''tukey'', ''hamming'' 중 선택해 주세요.');
            end
            
            W = w_phi * w_z';
        end
        
        %% Tukey 윈도우
        function w = tukeyWindow(obj, N, r)
            % Tukey 윈도우 생성
            %
            % 입력:
            %   N - 윈도우 길이
            %   r - 테이퍼 비율 (0~1)
            %
            % 출력:
            %   w - Tukey 윈도우 벡터
            
            if nargin < 3
                r = 0.5;
            end
            
            if r <= 0
                w = ones(N, 1);
                return;
            elseif r >= 1
                w = obj.hannWindow(N);
                return;
            end
            
            w = zeros(N, 1);
            
            for i = 1:N
                x = (i - 1) / (N - 1);
                
                if x < r / 2
                    w(i) = 0.5 * (1 + cos(2 * pi / r * (x - r / 2)));
                elseif x < 1 - r / 2
                    w(i) = 1;
                else
                    w(i) = 0.5 * (1 + cos(2 * pi / r * (x - 1 + r / 2)));
                end
            end
        end
        
        %% Hamming 윈도우
        function w = hammingWindow(obj, N)
            % Hamming 윈도우 생성
            %
            % 입력:
            %   N - 윈도우 길이
            %
            % 출력:
            %   w - Hamming 윈도우 벡터
            
            n = (0:N-1)';
            w = 0.54 - 0.46 * cos(2 * pi * n / (N - 1));
        end
        
        %% Hann 윈도우
        function w = hannWindow(obj, N)
            % Hann 윈도우 생성
            %
            % 입력:
            %   N - 윈도우 길이
            %
            % 출력:
            %   w - Hann 윈도우 벡터
            
            n = (0:N-1)';
            w = 0.5 * (1 - cos(2 * pi * n / (N - 1)));
        end
        
        %% 구면 벡터파 함수
        function [fr, ftheta, fphi, Y] = sphericalVectorWaveFunction(obj, s, M, n, r, theta, phi)
            % 구면 벡터파 함수 계산
            %
            % 입력:
            %   s     - 파 타입 (1 또는 2)
            %   M     - m 값 행렬
            %   n     - 차수
            %   r     - 반경
            %   theta - theta 각도 벡터
            %   phi   - phi 각도 벡터
            %
            % 출력:
            %   fr     - r 성분
            %   ftheta - theta 성분
            %   fphi   - phi 성분
            %   Y      - 정규화 계수
            
            m_values = M(1, :);
            num_m = length(m_values);
            num_points = length(theta);
            
            % Hankel 함수 (2종)
            kr = obj.k0 * r;
            hn = besselh(n + 0.5, 2, kr) .* sqrt(pi ./ (2 * kr));
            
            % Hankel 함수 도함수
            hn_deriv = sqrt(pi ./ (2 * kr)) .* ...
                (besselh(n - 0.5, 2, kr) - (n + 1) ./ kr .* besselh(n + 0.5, 2, kr));
            
            % 정규화 계수
            Y = zeros(num_points, num_m);
            fr = zeros(num_points, num_m);
            ftheta = zeros(num_points, num_m);
            fphi = zeros(num_points, num_m);
            
            for idx = 1:num_m
                m = m_values(idx);
                
                % 르장드르 함수
                [Pmn, dPmn] = obj.associatedLegendre(n, abs(m), cos(theta));
                
                % 음수 m 처리
                if m < 0
                    factor = (-1)^abs(m) * factorial(n - abs(m)) / factorial(n + abs(m));
                    Pmn = factor * Pmn;
                    dPmn = factor * dPmn;
                end
                
                % 정규화 계수
                norm_factor = sqrt((2 * n + 1) / (4 * pi) * factorial(n - abs(m)) / factorial(n + abs(m)));
                Y(:, idx) = norm_factor^2 * ones(num_points, 1);
                
                % 구면 조화 함수
                exp_phi = exp(1j * m * phi);
                
                if s == 1
                    % M 모드 (TE)
                    fr(:, idx) = zeros(num_points, 1);
                    ftheta(:, idx) = 1j * m ./ sin(theta) .* Pmn .* hn .* exp_phi * norm_factor;
                    fphi(:, idx) = -dPmn .* sin(theta) .* hn .* exp_phi * norm_factor;
                else
                    % N 모드 (TM)
                    fr(:, idx) = n * (n + 1) ./ (obj.k0 * r) .* Pmn .* hn .* exp_phi * norm_factor;
                    ftheta(:, idx) = 1 ./ (obj.k0 * r) .* dPmn .* sin(theta) .* ...
                        (hn + kr .* hn_deriv) .* exp_phi * norm_factor;
                    fphi(:, idx) = 1j * m ./ (obj.k0 * r .* sin(theta)) .* Pmn .* ...
                        (hn + kr .* hn_deriv) .* exp_phi * norm_factor;
                end
            end
            
            % NaN 및 Inf 처리
            fr(isnan(fr) | isinf(fr)) = 0;
            ftheta(isnan(ftheta) | isinf(ftheta)) = 0;
            fphi(isnan(fphi) | isinf(fphi)) = 0;
        end
        
        %% 구면 벡터파 함수 (Far-Field)
        function [xtheta, xphi] = sphericalVectorWaveFunctionFarField(obj, s, M, n, r, theta, phi)
            % Far-Field 구면 벡터파 함수 계산
            %
            % 입력:
            %   s     - 파 타입 (1 또는 2)
            %   M     - m 값 행렬
            %   n     - 차수
            %   r     - 반경
            %   theta - theta 각도 벡터
            %   phi   - phi 각도 벡터
            %
            % 출력:
            %   xtheta - theta 성분
            %   xphi   - phi 성분
            
            m_values = M(1, :);
            num_m = length(m_values);
            num_points = length(theta);
            
            kr = obj.k0 * r;
            
            % Far-Field 근사: 구면파 인자
            spherical_factor = exp(-1j * kr) / kr;
            
            xtheta = zeros(num_points, num_m);
            xphi = zeros(num_points, num_m);
            
            for idx = 1:num_m
                m = m_values(idx);
                
                % 르장드르 함수
                [Pmn, dPmn] = obj.associatedLegendre(n, abs(m), cos(theta));
                
                % 음수 m 처리
                if m < 0
                    factor = (-1)^abs(m) * factorial(n - abs(m)) / factorial(n + abs(m));
                    Pmn = factor * Pmn;
                    dPmn = factor * dPmn;
                end
                
                % 정규화 계수
                norm_factor = sqrt((2 * n + 1) / (4 * pi) * factorial(n - abs(m)) / factorial(n + abs(m)));
                
                % 구면 조화 함수
                exp_phi = exp(1j * m * phi);
                
                % Far-Field 위상 인자
                phase_factor = (-1j)^(n + 1) * spherical_factor;
                
                if s == 1
                    % M 모드 (TE)
                    xtheta(:, idx) = phase_factor .* 1j * m ./ sin(theta) .* Pmn .* exp_phi * norm_factor;
                    xphi(:, idx) = phase_factor .* (-dPmn .* sin(theta)) .* exp_phi * norm_factor;
                else
                    % N 모드 (TM)
                    xtheta(:, idx) = phase_factor .* dPmn .* sin(theta) .* exp_phi * norm_factor;
                    xphi(:, idx) = phase_factor .* 1j * m ./ sin(theta) .* Pmn .* exp_phi * norm_factor;
                end
            end
            
            % NaN 및 Inf 처리
            xtheta(isnan(xtheta) | isinf(xtheta)) = 0;
            xphi(isnan(xphi) | isinf(xphi)) = 0;
        end
        
        %% 연관 르장드르 함수
        function [Pmn, dPmn] = associatedLegendre(obj, n, m, x)
            % 연관 르장드르 함수 및 도함수 계산
            %
            % 입력:
            %   n - 차수
            %   m - 계수
            %   x - 입력 벡터 (cos(theta))
            %
            % 출력:
            %   Pmn  - 연관 르장드르 함수 값
            %   dPmn - 도함수 값
            
            x = x(:);
            num_points = length(x);
            
            % Octave의 legendre 함수 사용
            P_all = legendre(n, x');
            
            if m <= n
                Pmn = P_all(m + 1, :)';
            else
                Pmn = zeros(num_points, 1);
            end
            
            % 도함수 계산 (재귀 관계 사용)
            if m == 0
                if n == 0
                    dPmn = zeros(num_points, 1);
                else
                    P_n_minus_1 = legendre(n - 1, x');
                    dPmn = -P_all(2, :)';
                end
            else
                % dP_n^m / dtheta = m * cot(theta) * P_n^m + sqrt((n-m+1)*(n+m)) * P_n^(m-1)
                sin_theta = sqrt(1 - x.^2);
                cos_theta = x;
                
                if m - 1 >= 0 && m - 1 <= n
                    P_m_minus_1 = P_all(m, :)';
                else
                    P_m_minus_1 = zeros(num_points, 1);
                end
                
                cot_theta = cos_theta ./ (sin_theta + eps);
                
                dPmn = m * cot_theta .* Pmn - sqrt((n - m + 1) * (n + m)) * P_m_minus_1;
            end
            
            % NaN 처리
            Pmn(isnan(Pmn)) = 0;
            dPmn(isnan(dPmn)) = 0;
        end
        
    end
    
    methods (Static)
        
        %% 데이터 로드 유틸리티
        function data_nf = loadNFData(filename, format)
            % Near-Field 데이터 파일 로드
            %
            % 입력:
            %   filename - 파일 경로
            %   format   - 데이터 형식 ('cylindrical' 또는 'spherical')
            %
            % 출력:
            %   data_nf  - Near-Field 데이터 구조체
            
            if nargin < 2
                format = 'cylindrical';
            end
            
            raw_data = load(filename);
            
            switch lower(format)
                case 'cylindrical'
                    data_nf.r = raw_data(:, 1);
                    data_nf.phi = raw_data(:, 2);
                    data_nf.z = raw_data(:, 3);
                    data_nf.E = raw_data(:, 4:6);
                    
                case 'spherical'
                    data_nf.r = raw_data(:, 1);
                    data_nf.theta = raw_data(:, 2);
                    data_nf.phi = raw_data(:, 3);
                    data_nf.E = raw_data(:, 4:6);
                    
                otherwise
                    error('유효하지 않은 데이터 형식입니다. ''cylindrical'' 또는 ''spherical''을 선택해 주세요.');
            end
        end
        
        %% 데이터 저장 유틸리티
        function saveFFData(filename, data_nf2ff)
            % Far-Field 데이터 파일 저장
            %
            % 입력:
            %   filename   - 저장할 파일 경로
            %   data_nf2ff - Far-Field 데이터 구조체
            
            output_data = [data_nf2ff.theta, data_nf2ff.phi, ...
                          abs(data_nf2ff.Etheta), angle(data_nf2ff.Etheta), ...
                          abs(data_nf2ff.Ephi), angle(data_nf2ff.Ephi), ...
                          data_nf2ff.Eabs];
            
            save(filename, 'output_data', '-ascii', '-double');
        end
        
        %% 정보 출력
        function printInfo()
            % 클래스 사용 정보 출력
            
            fprintf('\n');
            fprintf('============================================\n');
            fprintf('  NF2FFConverter 클래스 사용 안내\n');
            fprintf('============================================\n');
            fprintf('\n');
            fprintf('1. 클래스 생성:\n');
            fprintf('   converter = NF2FFConverter(data_nf, frequency);\n');
            fprintf('\n');
            fprintf('2. 원통형 좌표계 변환 (FFT 방식):\n');
            fprintf('   data_ff = converter.transformCylindricalFFT(theta_range, phi_range, ''hamming'');\n');
            fprintf('\n');
            fprintf('3. 원통형 좌표계 변환 (수동 계산 방식):\n');
            fprintf('   data_ff = converter.transformCylindricalManual(theta_range, phi_range, ''hamming'');\n');
            fprintf('\n');
            fprintf('4. 구형 좌표계 변환:\n');
            fprintf('   data_ff = converter.transformSphericalManual(theta_range, phi_range);\n');
            fprintf('\n');
            fprintf('5. 플롯 함수:\n');
            fprintf('   converter.plotThetaCut(data_ff, theta, normalize, use_dB);\n');
            fprintf('   converter.plotPhiCut(data_ff, phi, normalize, use_dB);\n');
            fprintf('   converter.plot3DPattern(data_ff, normalize, use_dB);\n');
            fprintf('   converter.plot2DContour(data_ff, normalize, use_dB);\n');
            fprintf('\n');
            fprintf('6. 데이터 로드/저장:\n');
            fprintf('   data_nf = NF2FFConverter.loadNFData(filename, format);\n');
            fprintf('   NF2FFConverter.saveFFData(filename, data_ff);\n');
            fprintf('\n');
            fprintf('============================================\n');
            fprintf('\n');
        end
        
    end
    
end
```

---
## 사용 예시 스크립트
```matlab
% example_nf2ff.m
% NF2FFConverter 클래스 사용 예시 스크립트
% GNU Octave 11.3.0 호환

clear all;
close all;
clc;

%% 사용 정보 출력
NF2FFConverter.printInfo();

%% 파라미터 설정
frequency = 10e9;  % 10 GHz
c = 299792458;
lambda = c / frequency;

%% 테스트용 Near-Field 데이터 생성 (원통형 좌표계)
fprintf('테스트용 Near-Field 데이터 생성 중...\n');

% 측정 파라미터
r0 = 0.5;                           % 측정 반경 (m)
N_phi = 64;                         % phi 방향 샘플 수
M_z = 128;                          % z 방향 샘플 수
z_range = linspace(-1, 1, M_z);     % z 범위 (m)
phi_range_nf = linspace(0, 2*pi - 2*pi/N_phi, N_phi);  % phi 범위 (rad)

% 격자 생성
[PHI, Z] = meshgrid(phi_range_nf, z_range);
PHI = PHI';
Z = Z';
PHI = PHI(:);
Z = Z(:);
R = r0 * ones(size(PHI));

% 간단한 다이폴 안테나 모델 (테스트용)
k0 = 2 * pi / lambda;
theta_equiv = atan2(sqrt(r0^2 * ones(size(Z))), Z);
E_theta = sin(theta_equiv) .* exp(-1j * k0 * sqrt(r0^2 + Z.^2)) ./ sqrt(r0^2 + Z.^2);
E_phi = 0.5 * E_theta .* exp(1j * PHI);
E_z = cos(theta_equiv) .* exp(-1j * k0 * sqrt(r0^2 + Z.^2)) ./ sqrt(r0^2 + Z.^2);

% Near-Field 데이터 구조체 생성
data_nf.r = R;
data_nf.phi = PHI;
data_nf.z = Z;
data_nf.E = [zeros(size(E_phi)), E_phi, E_z];  % [Er, Ephi, Ez]

fprintf('Near-Field 데이터 생성 완료\n');
fprintf('  - 샘플 수: %d x %d = %d\n', N_phi, M_z, N_phi * M_z);
fprintf('  - 측정 반경: %.3f m\n', r0);
fprintf('  - Z 범위: %.3f ~ %.3f m\n', min(z_range), max(z_range));

%% NF2FFConverter 객체 생성
fprintf('\nNF2FFConverter 객체 생성 중...\n');
converter = NF2FFConverter(data_nf, frequency);
fprintf('객체 생성 완료\n');
fprintf('  - 주파수: %.2f GHz\n', frequency / 1e9);
fprintf('  - 파장: %.4f m\n', converter.lambda);
fprintf('  - 파수: %.4f rad/m\n', converter.k0);

%% Far-Field 변환 범위 설정
theta_range = linspace(0.1, pi - 0.1, 91);  % 0 ~ 180도 (특이점 회피)
phi_range = linspace(0, 2*pi - 2*pi/N_phi, N_phi);

%% 원통형 좌표계 FFT 변환
fprintf('\n원통형 좌표계 FFT 변환 수행 중...\n');
tic;
data_ff_fft = converter.transformCylindricalFFT(theta_range, phi_range, 'hamming');
elapsed_fft = toc;
fprintf('FFT 변환 완료 (소요 시간: %.2f 초)\n', elapsed_fft);

%% 원통형 좌표계 수동 변환 (선택적 - 시간이 오래 걸릴 수 있음)
% fprintf('\n원통형 좌표계 수동 변환 수행 중...\n');
% tic;
% data_ff_manual = converter.transformCylindricalManual(theta_range, phi_range, 'hamming');
% elapsed_manual = toc;
% fprintf('수동 변환 완료 (소요 시간: %.2f 초)\n', elapsed_manual);

%% 결과 플롯
fprintf('\n결과 플롯 생성 중...\n');

% Theta 컷 플롯 (theta = 90도)
figure(1);
converter.plotThetaCut(data_ff_fft, pi/2, true, true);
title('Theta = 90도 컷 패턴 (FFT 방식)');

% Phi 컷 플롯 (phi = 0도)
figure(2);
converter.plotPhiCut(data_ff_fft, 0, true, true);
title('Phi = 0도 컷 패턴 (FFT 방식)');

% 2D 등고선 플롯
figure(3);
converter.plot2DContour(data_ff_fft, true, true);
title('2D 등고선 패턴 (FFT 방식)');

% 3D 패턴 플롯
figure(4);
converter.plot3DPattern(data_ff_fft, true, false);
title('3D 방사 패턴 (FFT 방식)');

fprintf('플롯 생성 완료\n');

%% 결과 저장
fprintf('\n결과 저장 중...\n');
NF2FFConverter.saveFFData('ff_data_result.txt', data_ff_fft);
fprintf('결과 저장 완료: ff_data_result.txt\n');

%% 데이터 통계 출력
fprintf('\n============================================\n');
fprintf('Far-Field 데이터 통계\n');
fprintf('============================================\n');
fprintf('  - 데이터 포인트 수: %d\n', length(data_ff_fft.theta));
fprintf('  - Theta 범위: %.2f ~ %.2f 도\n', min(data_ff_fft.theta) * 180/pi, max(data_ff_fft.theta) * 180/pi);
fprintf('  - Phi 범위: %.2f ~ %.2f 도\n', min(data_ff_fft.phi) * 180/pi, max(data_ff_fft.phi) * 180/pi);
fprintf('  - |Eabs| 최대값: %.4e\n', max(abs(data_ff_fft.Eabs)));
fprintf('  - |Eabs| 최소값: %.4e\n', min(abs(data_ff_fft.Eabs)));
fprintf('============================================\n');

fprintf('\n프로그램 실행 완료\n');
```
---
## 구형 좌표계 변환 사용 예시
```matlab
% example_spherical_nf2ff.m
% 구형 좌표계 Near-Field to Far-Field 변환 예시
% GNU Octave 11.3.0 호환

clear all;
close all;
clc;

%% 파라미터 설정
frequency = 10e9;  % 10 GHz
c = 299792458;
lambda = c / frequency;
k0 = 2 * pi / lambda;

%% 테스트용 Near-Field 데이터 생성 (구형 좌표계)
fprintf('테스트용 구형 Near-Field 데이터 생성 중...\n');

% 측정 파라미터
r0 = 0.5;                               % 측정 반경 (m)
N_theta = 37;                           % theta 방향 샘플 수
N_phi = 72;                             % phi 방향 샘플 수
theta_range_nf = linspace(0.1, pi - 0.1, N_theta);  % theta 범위 (rad)
phi_range_nf = linspace(0, 2*pi - 2*pi/N_phi, N_phi);  % phi 범위 (rad)

% 격자 생성
[THETA, PHI] = meshgrid(theta_range_nf, phi_range_nf);
THETA = THETA(:);
PHI = PHI(:);
R = r0 * ones(size(THETA));

% 간단한 다이폴 안테나 모델 (테스트용)
E_theta = sin(THETA) .* exp(-1j * k0 * r0);
E_phi = 0.2 * sin(THETA) .* cos(PHI) .* exp(-1j * k0 * r0);
E_r = zeros(size(THETA));

% Near-Field 데이터 구조체 생성
data_nf.r = R;
data_nf.theta = THETA;
data_nf.phi = PHI;
data_nf.E = [E_r, E_theta, E_phi];  % [Er, Etheta, Ephi]

fprintf('구형 Near-Field 데이터 생성 완료\n');
fprintf('  - 샘플 수: %d x %d = %d\n', N_theta, N_phi, N_theta * N_phi);
fprintf('  - 측정 반경: %.3f m\n', r0);

%% NF2FFConverter 객체 생성
fprintf('\nNF2FFConverter 객체 생성 중...\n');
converter = NF2FFConverter(data_nf, frequency);
fprintf('객체 생성 완료\n');

%% Far-Field 변환 범위 설정
theta_range_ff = linspace(0.1, pi - 0.1, 37);
phi_range_ff = linspace(0, 2*pi - 2*pi/36, 36);

%% 구형 좌표계 수동 변환
fprintf('\n구형 좌표계 변환 수행 중...\n');
fprintf('(주의: 이 변환은 시간이 다소 걸릴 수 있습니다)\n');
tic;
data_ff_spherical = converter.transformSphericalManual(theta_range_ff, phi_range_ff);
elapsed = toc;
fprintf('구형 변환 완료 (소요 시간: %.2f 초)\n', elapsed);

%% 결과 플롯
fprintf('\n결과 플롯 생성 중...\n');

% Theta 컷 플롯
figure(1);
converter.plotThetaCut(data_ff_spherical, pi/2, true, true);
title('구형 변환 - Theta = 90도 컷 패턴');

% Phi 컷 플롯
figure(2);
converter.plotPhiCut(data_ff_spherical, 0, true, true);
title('구형 변환 - Phi = 0도 컷 패턴');

% 2D 등고선 플롯
figure(3);
converter.plot2DContour(data_ff_spherical, true, true);
title('구형 변환 - 2D 등고선 패턴');

fprintf('플롯 생성 완료\n');
fprintf('\n프로그램 실행 완료\n');
```

---
## 실제 측정 데이터를 로드하여 사용하는 예시
```matlab
% example_load_data.m
% 실제 측정 데이터 로드 및 변환 예시
% GNU Octave 11.3.0 호환

clear all;
close all;
clc;

%% 파라미터 설정
frequency = 10e9;  % 측정 주파수 (Hz)

%% 데이터 파일 형식 안내
fprintf('============================================\n');
fprintf('Near-Field 데이터 파일 형식 안내\n');
fprintf('============================================\n');
fprintf('\n');
fprintf('원통형 좌표계 데이터 파일 형식:\n');
fprintf('  r(m)  phi(rad)  z(m)  Er_real  Er_imag  Ephi_real  Ephi_imag  Ez_real  Ez_imag\n');
fprintf('  또는\n');
fprintf('  r(m)  phi(rad)  z(m)  Er  Ephi  Ez (복소수)\n');
fprintf('\n');
fprintf('구형 좌표계 데이터 파일 형식:\n');
fprintf('  r(m)  theta(rad)  phi(rad)  Er  Etheta  Ephi (복소수)\n');
fprintf('============================================\n\n');

%% 데이터 로드 (예시 - 실제 파일 경로로 수정 필요)
% 아래 코드는 데이터 파일이 있을 경우 사용하세요.

% try
%     % 원통형 좌표계 데이터 로드
%     data_nf = NF2FFConverter.loadNFData('nf_data_cylindrical.txt', 'cylindrical');
%     fprintf('원통형 Near-Field 데이터 로드 완료\n');
%     
%     % NF2FFConverter 객체 생성
%     converter = NF2FFConverter(data_nf, frequency);
%     
%     % Far-Field 변환 범위 설정
%     theta_range = linspace(0.1, pi - 0.1, 181);
%     phi_range = linspace(0, 2*pi, 360);
%     
%     % FFT 방식 변환
%     data_ff = converter.transformCylindricalFFT(theta_range, phi_range, 'hamming');
%     
%     % 결과 플롯
%     converter.plotThetaCut(data_ff, pi/2, true, true);
%     converter.plotPhiCut(data_ff, 0, true, true);
%     converter.plot3DPattern(data_ff, true, false);
%     
%     % 결과 저장
%     NF2FFConverter.saveFFData('ff_result.txt', data_ff);
%     
% catch err
%     fprintf('데이터 로드 오류: %s\n', err.message);
% end

%% 수동 데이터 입력 예시
fprintf('수동 데이터 입력 예시:\n\n');

% 데이터 구조체 직접 생성
data_nf_manual.r = [0.5; 0.5; 0.5; 0.5];           % 반경 (m)
data_nf_manual.phi = [0; pi/2; pi; 3*pi/2];        % phi 각도 (rad)
data_nf_manual.z = [0; 0; 0; 0];                   % z 좌표 (m)
data_nf_manual.E = [0, 1+0.5j, 0.2-0.1j;           % [Er, Ephi, Ez]
                    0, 0.8+0.3j, 0.15-0.05j;
                    0, 1.1+0.4j, 0.25-0.15j;
                    0, 0.9+0.35j, 0.18-0.08j];

fprintf('data_nf 구조체 필드:\n');
fprintf('  .r    - 반경 벡터 (m)\n');
fprintf('  .phi  - phi 각도 벡터 (rad)\n');
fprintf('  .z    - z 좌표 벡터 (m)\n');
fprintf('  .E    - 전계 성분 행렬 [Er, Ephi, Ez] (복소수)\n');
fprintf('\n');

fprintf('프로그램 완료\n');
```

---
## 추가 유틸리티 함수들을 포함한 별도 파일
```matlab
% nf2ff_utils.m
% NF2FF 변환을 위한 유틸리티 함수 모음
% GNU Octave 11.3.0 호환

%% CSV 파일에서 Near-Field 데이터 로드
function data_nf = loadNFDataFromCSV(filename, coord_type)
    % CSV 파일에서 Near-Field 데이터 로드
    %
    % 입력:
    %   filename   - CSV 파일 경로
    %   coord_type - 좌표계 종류 ('cylindrical' 또는 'spherical')
    %
    % 출력:
    %   data_nf    - Near-Field 데이터 구조체
    
    if nargin < 2
        coord_type = 'cylindrical';
    end
    
    % CSV 파일 읽기
    raw_data = csvread(filename, 1, 0);  % 첫 번째 행(헤더) 스킵
    
    switch lower(coord_type)
        case 'cylindrical'
            data_nf.r = raw_data(:, 1);
            data_nf.phi = raw_data(:, 2);
            data_nf.z = raw_data(:, 3);
            
            % 복소수 전계 데이터 처리
            if size(raw_data, 2) >= 9
                % 실수부/허수부 분리된 경우
                Er = raw_data(:, 4) + 1j * raw_data(:, 5);
                Ephi = raw_data(:, 6) + 1j * raw_data(:, 7);
                Ez = raw_data(:, 8) + 1j * raw_data(:, 9);
            else
                % 크기/위상 형식인 경우
                Er = raw_data(:, 4) .* exp(1j * raw_data(:, 5));
                Ephi = raw_data(:, 6) .* exp(1j * raw_data(:, 7));
                Ez = raw_data(:, 8) .* exp(1j * raw_data(:, 9));
            end
            data_nf.E = [Er, Ephi, Ez];
            
        case 'spherical'
            data_nf.r = raw_data(:, 1);
            data_nf.theta = raw_data(:, 2);
            data_nf.phi = raw_data(:, 3);
            
            % 복소수 전계 데이터 처리
            if size(raw_data, 2) >= 9
                Er = raw_data(:, 4) + 1j * raw_data(:, 5);
                Etheta = raw_data(:, 6) + 1j * raw_data(:, 7);
                Ephi = raw_data(:, 8) + 1j * raw_data(:, 9);
            else
                Er = raw_data(:, 4) .* exp(1j * raw_data(:, 5));
                Etheta = raw_data(:, 6) .* exp(1j * raw_data(:, 7));
                Ephi = raw_data(:, 8) .* exp(1j * raw_data(:, 9));
            end
            data_nf.E = [Er, Etheta, Ephi];
            
        otherwise
            error('유효하지 않은 좌표계입니다.');
    end
end

%% Far-Field 데이터를 CSV 파일로 저장
function saveFFDataToCSV(filename, data_ff)
    % Far-Field 데이터를 CSV 파일로 저장
    %
    % 입력:
    %   filename - 저장할 파일 경로
    %   data_ff  - Far-Field 데이터 구조체
    
    % 파일 열기
    fid = fopen(filename, 'w');
    
    % 헤더 작성
    fprintf(fid, 'theta_rad,phi_rad,theta_deg,phi_deg,');
    fprintf(fid, 'Etheta_mag,Etheta_phase,Ephi_mag,Ephi_phase,');
    fprintf(fid, 'Eabs,Eabs_dB\n');
    
    % 데이터 작성
    for i = 1:length(data_ff.theta)
        theta_rad = data_ff.theta(i);
        phi_rad = data_ff.phi(i);
        theta_deg = theta_rad * 180 / pi;
        phi_deg = phi_rad * 180 / pi;
        
        Etheta_mag = abs(data_ff.Etheta(i));
        Etheta_phase = angle(data_ff.Etheta(i));
        Ephi_mag = abs(data_ff.Ephi(i));
        Ephi_phase = angle(data_ff.Ephi(i));
        
        Eabs_val = abs(data_ff.Eabs(i));
        Eabs_dB = 20 * log10(Eabs_val + eps);
        
        fprintf(fid, '%.6f,%.6f,%.2f,%.2f,', theta_rad, phi_rad, theta_deg, phi_deg);
        fprintf(fid, '%.6e,%.6f,%.6e,%.6f,', Etheta_mag, Etheta_phase, Ephi_mag, Ephi_phase);
        fprintf(fid, '%.6e,%.2f\n', Eabs_val, Eabs_dB);
    end
    
    fclose(fid);
    fprintf('데이터 저장 완료: %s\n', filename);
end

%% Far-Field 패턴 비교 함수
function compareFFPatterns(data_ff1, data_ff2, label1, label2, theta_cut)
    % 두 Far-Field 패턴을 비교하여 플롯
    %
    % 입력:
    %   data_ff1  - 첫 번째 Far-Field 데이터
    %   data_ff2  - 두 번째 Far-Field 데이터
    %   label1    - 첫 번째 데이터 라벨
    %   label2    - 두 번째 데이터 라벨
    %   theta_cut - 비교할 theta 각도 (rad)
    
    if nargin < 5
        theta_cut = pi / 2;
    end
    
    % 첫 번째 데이터에서 theta 컷 추출
    tol = 0.01;
    idx1 = find(abs(data_ff1.theta - theta_cut) < tol);
    phi1 = data_ff1.phi(idx1);
    Eabs1 = abs(data_ff1.Eabs(idx1));
    Eabs1_norm = Eabs1 / max(Eabs1);
    Eabs1_dB = 20 * log10(Eabs1_norm + eps);
    
    % 두 번째 데이터에서 theta 컷 추출
    idx2 = find(abs(data_ff2.theta - theta_cut) < tol);
    phi2 = data_ff2.phi(idx2);
    Eabs2 = abs(data_ff2.Eabs(idx2));
    Eabs2_norm = Eabs2 / max(Eabs2);
    Eabs2_dB = 20 * log10(Eabs2_norm + eps);
    
    % 정렬
    [phi1_sorted, sort_idx1] = sort(phi1);
    Eabs1_sorted = Eabs1_dB(sort_idx1);
    
    [phi2_sorted, sort_idx2] = sort(phi2);
    Eabs2_sorted = Eabs2_dB(sort_idx2);
    
    % 플롯
    figure();
    
    subplot(2, 1, 1);
    plot(phi1_sorted * 180 / pi, Eabs1_sorted, 'b-', 'LineWidth', 1.5);
    hold on;
    plot(phi2_sorted * 180 / pi, Eabs2_sorted, 'r--', 'LineWidth', 1.5);
    hold off;
    xlabel('Phi (도)');
    ylabel('정규화 크기 (dB)');
    title(sprintf('Far-Field 패턴 비교 (Theta = %.1f도)', theta_cut * 180 / pi));
    legend(label1, label2, 'Location', 'best');
    xlim([0 360]);
    grid on;
    
    % 차이 계산 및 플롯
    if length(phi1_sorted) == length(phi2_sorted)
        diff_dB = abs(Eabs1_sorted - Eabs2_sorted);
        
        subplot(2, 1, 2);
        plot(phi1_sorted * 180 / pi, diff_dB, 'k-', 'LineWidth', 1.5);
        xlabel('Phi (도)');
        ylabel('차이 (dB)');
        title('두 패턴 간의 차이');
        xlim([0 360]);
        grid on;
        
        fprintf('평균 차이: %.2f dB\n', mean(diff_dB));
        fprintf('최대 차이: %.2f dB\n', max(diff_dB));
        fprintf('RMS 차이: %.2f dB\n', sqrt(mean(diff_dB.^2)));
    else
        warning('두 데이터의 샘플 수가 달라 차이 계산을 수행할 수 없습니다.');
    end
end

%% 극좌표 패턴 플롯
function plotPolarPattern(data_ff, theta_cut, normalize)
    % 극좌표 형식으로 Far-Field 패턴 플롯
    %
    % 입력:
    %   data_ff   - Far-Field 데이터 구조체
    %   theta_cut - 플롯할 theta 각도 (rad)
    %   normalize - 정규화 여부 (true/false)
    
    if nargin < 3
        normalize = true;
    end
    
    % Theta 컷 추출
    tol = 0.01;
    idx = find(abs(data_ff.theta - theta_cut) < tol);
    
    phi_cut = data_ff.phi(idx);
    Eabs_cut = abs(data_ff.Eabs(idx));
    
    if normalize
        Eabs_cut = Eabs_cut / max(Eabs_cut);
    end
    
    % 정렬
    [phi_sorted, sort_idx] = sort(phi_cut);
    Eabs_sorted = Eabs_cut(sort_idx);
    
    % 극좌표 플롯
    figure();
    polar(phi_sorted, Eabs_sorted, 'b-');
    title(sprintf('극좌표 패턴 (Theta = %.1f도)', theta_cut * 180 / pi));
end

%% 빔폭 계산
function [hpbw, fnbw] = calculateBeamwidth(data_ff, theta_cut)
    % 반전력 빔폭(HPBW)과 첫 번째 영점간 빔폭(FNBW) 계산
    %
    % 입력:
    %   data_ff   - Far-Field 데이터 구조체
    %   theta_cut - 계산할 theta 각도 (rad)
    %
    % 출력:
    %   hpbw - 반전력 빔폭 (도)
    %   fnbw - 첫 번째 영점간 빔폭 (도)
    
    % Theta 컷 추출
    tol = 0.01;
    idx = find(abs(data_ff.theta - theta_cut) < tol);
    
    phi_cut = data_ff.phi(idx);
    Eabs_cut = abs(data_ff.Eabs(idx));
    
    % 정규화
    Eabs_norm = Eabs_cut / max(Eabs_cut);
    Eabs_dB = 20 * log10(Eabs_norm + eps);
    
    % 정렬
    [phi_sorted, sort_idx] = sort(phi_cut);
    Eabs_sorted = Eabs_dB(sort_idx);

    % 최대값 위치 찾기
    [max_val, max_idx] = max(Eabs_sorted);
    
    % HPBW 계산 (-3dB 점 찾기)
    half_power_level = max_val - 3;
    
    % 왼쪽 -3dB 점 찾기
    left_idx = max_idx;
    while left_idx > 1 && Eabs_sorted(left_idx) > half_power_level
        left_idx = left_idx - 1;
    end
    
    % 보간하여 정확한 위치 찾기
    if left_idx >= 1 && left_idx < length(Eabs_sorted)
        if Eabs_sorted(left_idx + 1) ~= Eabs_sorted(left_idx)
            alpha_left = (half_power_level - Eabs_sorted(left_idx)) / ...
                        (Eabs_sorted(left_idx + 1) - Eabs_sorted(left_idx));
            phi_left = phi_sorted(left_idx) + alpha_left * ...
                      (phi_sorted(left_idx + 1) - phi_sorted(left_idx));
        else
            phi_left = phi_sorted(left_idx);
        end
    else
        phi_left = phi_sorted(1);
    end
    
    % 오른쪽 -3dB 점 찾기
    right_idx = max_idx;
    while right_idx < length(Eabs_sorted) && Eabs_sorted(right_idx) > half_power_level
        right_idx = right_idx + 1;
    end
    
    % 보간하여 정확한 위치 찾기
    if right_idx <= length(Eabs_sorted) && right_idx > 1
        if Eabs_sorted(right_idx) ~= Eabs_sorted(right_idx - 1)
            alpha_right = (half_power_level - Eabs_sorted(right_idx - 1)) / ...
                         (Eabs_sorted(right_idx) - Eabs_sorted(right_idx - 1));
            phi_right = phi_sorted(right_idx - 1) + alpha_right * ...
                       (phi_sorted(right_idx) - phi_sorted(right_idx - 1));
        else
            phi_right = phi_sorted(right_idx);
        end
    else
        phi_right = phi_sorted(end);
    end
    
    % HPBW 계산
    hpbw = abs(phi_right - phi_left) * 180 / pi;
    
    % FNBW 계산 (첫 번째 영점 찾기)
    null_threshold = max_val - 20;  % -20dB를 영점으로 간주
    
    % 왼쪽 영점 찾기
    left_null_idx = left_idx;
    while left_null_idx > 1 && Eabs_sorted(left_null_idx) > null_threshold
        left_null_idx = left_null_idx - 1;
    end
    phi_left_null = phi_sorted(max(1, left_null_idx));
    
    % 오른쪽 영점 찾기
    right_null_idx = right_idx;
    while right_null_idx < length(Eabs_sorted) && Eabs_sorted(right_null_idx) > null_threshold
        right_null_idx = right_null_idx + 1;
    end
    phi_right_null = phi_sorted(min(length(phi_sorted), right_null_idx));
    
    % FNBW 계산
    fnbw = abs(phi_right_null - phi_left_null) * 180 / pi;
    
    fprintf('빔폭 계산 결과 (Theta = %.1f도):\n', theta_cut * 180 / pi);
    fprintf('  HPBW (반전력 빔폭): %.2f 도\n', hpbw);
    fprintf('  FNBW (첫 번째 영점간 빔폭): %.2f 도\n', fnbw);
end

%% 사이드로브 레벨 계산
function [sll, sll_angle] = calculateSidelobeLevel(data_ff, theta_cut)
    % 사이드로브 레벨(SLL) 계산
    %
    % 입력:
    %   data_ff   - Far-Field 데이터 구조체
    %   theta_cut - 계산할 theta 각도 (rad)
    %
    % 출력:
    %   sll       - 사이드로브 레벨 (dB)
    %   sll_angle - 사이드로브 위치 (도)
    
    % Theta 컷 추출
    tol = 0.01;
    idx = find(abs(data_ff.theta - theta_cut) < tol);
    
    phi_cut = data_ff.phi(idx);
    Eabs_cut = abs(data_ff.Eabs(idx));
    
    % 정규화
    Eabs_norm = Eabs_cut / max(Eabs_cut);
    Eabs_dB = 20 * log10(Eabs_norm + eps);
    
    % 정렬
    [phi_sorted, sort_idx] = sort(phi_cut);
    Eabs_sorted = Eabs_dB(sort_idx);
    
    % 최대값 위치 찾기
    [max_val, max_idx] = max(Eabs_sorted);
    
    % 피크 찾기 (간단한 방법)
    peaks = [];
    peak_angles = [];
    
    for i = 2:length(Eabs_sorted)-1
        if Eabs_sorted(i) > Eabs_sorted(i-1) && Eabs_sorted(i) > Eabs_sorted(i+1)
            % 메인 로브 제외 (메인 로브 근처 ±30도 제외)
            angle_diff = abs(phi_sorted(i) - phi_sorted(max_idx)) * 180 / pi;
            if angle_diff > 30 && angle_diff < 330
                peaks = [peaks; Eabs_sorted(i)];
                peak_angles = [peak_angles; phi_sorted(i) * 180 / pi];
            end
        end
    end
    
    if ~isempty(peaks)
        [sll, sll_idx] = max(peaks);
        sll_angle = peak_angles(sll_idx);
        sll = sll - max_val;  % 메인 로브 대비 상대값
    else
        sll = NaN;
        sll_angle = NaN;
        warning('사이드로브를 찾을 수 없습니다.');
    end
    
    fprintf('사이드로브 레벨 계산 결과 (Theta = %.1f도):\n', theta_cut * 180 / pi);
    fprintf('  SLL: %.2f dB\n', sll);
    fprintf('  사이드로브 위치: %.2f 도\n', sll_angle);
end

%% 지향성 계산
function D = calculateDirectivity(data_ff)
    % 안테나 지향성 계산
    %
    % 입력:
    %   data_ff - Far-Field 데이터 구조체
    %
    % 출력:
    %   D       - 지향성 (dBi)
    
    theta_unique = unique(data_ff.theta);
    phi_unique = unique(data_ff.phi);
    
    N_theta = length(theta_unique);
    N_phi = length(phi_unique);
    
    % 격자 생성
    Eabs_grid = zeros(N_theta, N_phi);
    
    for i = 1:N_theta
        for j = 1:N_phi
            idx = find(abs(data_ff.theta - theta_unique(i)) < 1e-6 & ...
                      abs(data_ff.phi - phi_unique(j)) < 1e-6);
            if ~isempty(idx)
                Eabs_grid(i, j) = abs(data_ff.Eabs(idx(1)));
            end
        end
    end
    
    % 전력 패턴
    U = Eabs_grid.^2;
    
    % 최대 복사 강도
    U_max = max(U(:));
    
    % 전체 복사 전력 계산 (구면 적분)
    delta_theta = theta_unique(2) - theta_unique(1);
    delta_phi = phi_unique(2) - phi_unique(1);
    
    P_rad = 0;
    for i = 1:N_theta
        for j = 1:N_phi
            P_rad = P_rad + U(i, j) * sin(theta_unique(i)) * delta_theta * delta_phi;
        end
    end
    
    % 지향성 계산
    D_linear = 4 * pi * U_max / P_rad;
    D = 10 * log10(D_linear);
    
    fprintf('지향성 계산 결과:\n');
    fprintf('  D = %.2f dBi (%.2f 선형)\n', D, D_linear);
end

%% 프로브 보정 함수
function data_nf_corrected = applyProbeCorrection(data_nf, probe_pattern, frequency)
    % 프로브 보정 적용
    %
    % 입력:
    %   data_nf      - 원본 Near-Field 데이터
    %   probe_pattern - 프로브 패턴 데이터 (struct)
    %   frequency    - 주파수 (Hz)
    %
    % 출력:
    %   data_nf_corrected - 보정된 Near-Field 데이터
    
    fprintf('프로브 보정 적용 중...\n');
    
    % 프로브 패턴 보간
    % probe_pattern은 .theta, .phi, .Etheta, .Ephi 필드를 가져야 함
    
    data_nf_corrected = data_nf;
    
    % 간단한 프로브 보정 (이상적인 경우)
    % 실제 구현에서는 프로브 패턴에 따른 디컨볼루션 필요
    
    if isfield(data_nf, 'theta')
        % 구형 좌표계
        for i = 1:length(data_nf.theta)
            % 프로브 패턴 값 보간
            probe_factor = interp2(probe_pattern.theta_grid, probe_pattern.phi_grid, ...
                                  probe_pattern.correction, ...
                                  data_nf.theta(i), data_nf.phi(i), 'linear', 1);
            
            data_nf_corrected.E(i, :) = data_nf.E(i, :) / probe_factor;
        end
    else
        % 원통형 좌표계
        warning('원통형 좌표계 프로브 보정은 아직 구현되지 않았습니다.');
        data_nf_corrected = data_nf;
    end
    
    fprintf('프로브 보정 완료\n');
end

%% 위상 중심 계산
function [pc_x, pc_y, pc_z] = calculatePhaseCenter(data_ff, frequency)
    % 안테나 위상 중심 계산
    %
    % 입력:
    %   data_ff   - Far-Field 데이터 구조체
    %   frequency - 주파수 (Hz)
    %
    % 출력:
    %   pc_x, pc_y, pc_z - 위상 중심 좌표 (m)
    
    c = 299792458;
    lambda = c / frequency;
    k0 = 2 * pi / lambda;
    
    % E-plane (phi = 0) 위상 추출
    tol = 0.01;
    idx_E = find(abs(data_ff.phi) < tol | abs(data_ff.phi - 2*pi) < tol);
    theta_E = data_ff.theta(idx_E);
    phase_E = unwrap(angle(data_ff.Etheta(idx_E)));
    
    % H-plane (phi = pi/2) 위상 추출
    idx_H = find(abs(data_ff.phi - pi/2) < tol);
    theta_H = data_ff.theta(idx_H);
    phase_H = unwrap(angle(data_ff.Etheta(idx_H)));
    
    % 위상 기울기로부터 위상 중심 계산
    % phase = k0 * r * cos(theta) + phase_0
    % d(phase)/d(theta) = -k0 * r * sin(theta)
    
    % E-plane 위상 중심 (z 방향)
    if length(theta_E) > 1
        [theta_E_sorted, sort_idx] = sort(theta_E);
        phase_E_sorted = phase_E(sort_idx);
        
        % 선형 피팅
        valid_idx = theta_E_sorted > 0.1 & theta_E_sorted < pi - 0.1;
        if sum(valid_idx) > 2
            p = polyfit(cos(theta_E_sorted(valid_idx)), phase_E_sorted(valid_idx), 1);
            pc_z = -p(1) / k0;
        else
            pc_z = 0;
        end
    else
        pc_z = 0;
    end
    
    % 간단한 근사로 x, y 위상 중심은 0으로 설정
    pc_x = 0;
    pc_y = 0;
    
    fprintf('위상 중심 계산 결과:\n');
    fprintf('  X: %.4f m (%.4f lambda)\n', pc_x, pc_x / lambda);
    fprintf('  Y: %.4f m (%.4f lambda)\n', pc_y, pc_y / lambda);
    fprintf('  Z: %.4f m (%.4f lambda)\n', pc_z, pc_z / lambda);
end

%% 데이터 유효성 검사
function isValid = validateNFData(data_nf, coord_type)
    % Near-Field 데이터 유효성 검사
    %
    % 입력:
    %   data_nf    - Near-Field 데이터 구조체
    %   coord_type - 좌표계 종류 ('cylindrical' 또는 'spherical')
    %
    % 출력:
    %   isValid    - 유효성 여부 (true/false)
    
    isValid = true;
    
    fprintf('Near-Field 데이터 유효성 검사 중...\n');
    
    % 필수 필드 확인
    switch lower(coord_type)
        case 'cylindrical'
            required_fields = {'r', 'phi', 'z', 'E'};
        case 'spherical'
            required_fields = {'r', 'theta', 'phi', 'E'};
        otherwise
            error('유효하지 않은 좌표계입니다.');
    end
    
    for i = 1:length(required_fields)
        if ~isfield(data_nf, required_fields{i})
            fprintf('  오류: 필수 필드 ''%s''가 없습니다.\n', required_fields{i});
            isValid = false;
        end
    end
    
    if ~isValid
        return;
    end
    
    % 데이터 크기 확인
    n_points = length(data_nf.r);
    
    if size(data_nf.E, 1) ~= n_points
        fprintf('  오류: E 필드의 행 수(%d)가 좌표 데이터 수(%d)와 일치하지 않습니다.\n', ...
                size(data_nf.E, 1), n_points);
        isValid = false;
    end
    
    if size(data_nf.E, 2) ~= 3
        fprintf('  오류: E 필드는 3개의 열(성분)을 가져야 합니다. 현재: %d\n', size(data_nf.E, 2));
        isValid = false;
    end
    
    % NaN/Inf 확인
    if any(isnan(data_nf.E(:))) || any(isinf(data_nf.E(:)))
        fprintf('  경고: E 필드에 NaN 또는 Inf 값이 포함되어 있습니다.\n');
        nan_count = sum(isnan(data_nf.E(:)));
        inf_count = sum(isinf(data_nf.E(:)));
        fprintf('    NaN 개수: %d, Inf 개수: %d\n', nan_count, inf_count);
    end
    
    % 좌표 범위 확인
    if strcmp(lower(coord_type), 'cylindrical')
        if any(data_nf.phi < 0) || any(data_nf.phi > 2*pi + 0.01)
            fprintf('  경고: phi 값이 [0, 2*pi] 범위를 벗어납니다.\n');
        end
    else
        if any(data_nf.theta < 0) || any(data_nf.theta > pi + 0.01)
            fprintf('  경고: theta 값이 [0, pi] 범위를 벗어납니다.\n');
        end
        if any(data_nf.phi < 0) || any(data_nf.phi > 2*pi + 0.01)
            fprintf('  경고: phi 값이 [0, 2*pi] 범위를 벗어납니다.\n');
        end
    end
    
    % 반경 확인
    r_unique = unique(data_nf.r);
    if length(r_unique) > 1
        fprintf('  정보: 다중 반경 데이터 감지 (반경 수: %d)\n', length(r_unique));
        fprintf('    반경 범위: %.4f ~ %.4f m\n', min(r_unique), max(r_unique));
    else
        fprintf('  정보: 단일 반경 데이터 (r = %.4f m)\n', r_unique(1));
    end
    
    % 샘플링 간격 확인
    if strcmp(lower(coord_type), 'cylindrical')
        phi_unique = unique(data_nf.phi);
        z_unique = unique(data_nf.z);
        
        if length(phi_unique) > 1
            delta_phi = mean(diff(sort(phi_unique)));
            fprintf('  정보: phi 샘플링 간격: %.2f 도\n', delta_phi * 180 / pi);
        end
        if length(z_unique) > 1
            delta_z = mean(diff(sort(z_unique)));
            fprintf('  정보: z 샘플링 간격: %.4f m\n', delta_z);
        end
    else
        theta_unique = unique(data_nf.theta);
        phi_unique = unique(data_nf.phi);
        
        if length(theta_unique) > 1
            delta_theta = mean(diff(sort(theta_unique)));
            fprintf('  정보: theta 샘플링 간격: %.2f 도\n', delta_theta * 180 / pi);
        end
        if length(phi_unique) > 1
            delta_phi = mean(diff(sort(phi_unique)));
            fprintf('  정보: phi 샘플링 간격: %.2f 도\n', delta_phi * 180 / pi);
        end
    end
    
    fprintf('  총 데이터 포인트 수: %d\n', n_points);
    
    if isValid
        fprintf('데이터 유효성 검사 완료: 유효함\n');
    else
        fprintf('데이터 유효성 검사 완료: 오류 발견\n');
    end
end

%% Near-Field 데이터 리샘플링
function data_nf_resampled = resampleNFData(data_nf, coord_type, new_samples)
    % Near-Field 데이터 리샘플링
    %
    % 입력:
    %   data_nf     - 원본 Near-Field 데이터
    %   coord_type  - 좌표계 종류 ('cylindrical' 또는 'spherical')
    %   new_samples - 새로운 샘플 수 [N1, N2] (예: [N_phi, N_z] 또는 [N_theta, N_phi])
    %
    % 출력:
    %   data_nf_resampled - 리샘플링된 Near-Field 데이터
    
    fprintf('Near-Field 데이터 리샘플링 중...\n');
    
    switch lower(coord_type)
        case 'cylindrical'
            % 원본 데이터 추출
            phi_unique = unique(data_nf.phi);
            z_unique = unique(data_nf.z);
            r0 = data_nf.r(1);
            
            N_phi_old = length(phi_unique);
            N_z_old = length(z_unique);
            
            % 새로운 샘플 격자 생성
            N_phi_new = new_samples(1);
            N_z_new = new_samples(2);
            
            phi_new = linspace(min(phi_unique), max(phi_unique), N_phi_new);
            z_new = linspace(min(z_unique), max(z_unique), N_z_new);
            
            [PHI_new, Z_new] = meshgrid(phi_new, z_new);
            PHI_new = PHI_new';
            Z_new = Z_new';
            
            % 원본 데이터를 격자 형태로 변환
            E_grid = zeros(N_phi_old, N_z_old, 3);
            for i = 1:length(data_nf.phi)
                [~, phi_idx] = min(abs(phi_unique - data_nf.phi(i)));
                [~, z_idx] = min(abs(z_unique - data_nf.z(i)));
                E_grid(phi_idx, z_idx, :) = data_nf.E(i, :);
            end
            
            % 각 전계 성분 보간
            [PHI_old, Z_old] = meshgrid(phi_unique, z_unique);
            PHI_old = PHI_old';
            Z_old = Z_old';
            
            E_new = zeros(N_phi_new * N_z_new, 3);
            for comp = 1:3
                E_interp = interp2(PHI_old, Z_old, E_grid(:,:,comp), ...
                                  PHI_new, Z_new, 'spline', 0);
                E_new(:, comp) = E_interp(:);
            end
            
            % 출력 구조체 생성
            data_nf_resampled.r = r0 * ones(N_phi_new * N_z_new, 1);
            data_nf_resampled.phi = PHI_new(:);
            data_nf_resampled.z = Z_new(:);
            data_nf_resampled.E = E_new;
            
        case 'spherical'
            % 원본 데이터 추출
            theta_unique = unique(data_nf.theta);
            phi_unique = unique(data_nf.phi);
            r0 = data_nf.r(1);
            
            N_theta_old = length(theta_unique);
            N_phi_old = length(phi_unique);
            
            % 새로운 샘플 격자 생성
            N_theta_new = new_samples(1);
            N_phi_new = new_samples(2);
            
            theta_new = linspace(min(theta_unique), max(theta_unique), N_theta_new);
            phi_new = linspace(min(phi_unique), max(phi_unique), N_phi_new);
            
            [THETA_new, PHI_new] = meshgrid(theta_new, phi_new);
            
            % 원본 데이터를 격자 형태로 변환
            E_grid = zeros(N_phi_old, N_theta_old, 3);
            for i = 1:length(data_nf.theta)
                [~, theta_idx] = min(abs(theta_unique - data_nf.theta(i)));
                [~, phi_idx] = min(abs(phi_unique - data_nf.phi(i)));
                E_grid(phi_idx, theta_idx, :) = data_nf.E(i, :);
            end
            
            % 각 전계 성분 보간
            [THETA_old, PHI_old] = meshgrid(theta_unique, phi_unique);
            
            E_new = zeros(N_theta_new * N_phi_new, 3);
            for comp = 1:3
                E_interp = interp2(THETA_old, PHI_old, E_grid(:,:,comp), ...
                                  THETA_new, PHI_new, 'spline', 0);
                E_new(:, comp) = E_interp(:);
            end
            
            % 출력 구조체 생성
            data_nf_resampled.r = r0 * ones(N_theta_new * N_phi_new, 1);
            data_nf_resampled.theta = THETA_new(:);
            data_nf_resampled.phi = PHI_new(:);
            data_nf_resampled.E = E_new;
            
        otherwise
            error('유효하지 않은 좌표계입니다.');
    end
    
    fprintf('리샘플링 완료\n');
    fprintf('  원본 샘플 수: %d\n', length(data_nf.r));
    fprintf('  새로운 샘플 수: %d\n', length(data_nf_resampled.r));
end

%% 노이즈 필터링
function data_nf_filtered = filterNFData(data_nf, coord_type, filter_type, filter_param)
    % Near-Field 데이터 노이즈 필터링
    %
    % 입력:
    %   data_nf      - 원본 Near-Field 데이터
    %   coord_type   - 좌표계 종류 ('cylindrical' 또는 'spherical')
    %   filter_type  - 필터 종류 ('median', 'gaussian', 'moving_average')
    %   filter_param - 필터 파라미터 (윈도우 크기 등)
    %
    % 출력:
    %   data_nf_filtered - 필터링된 Near-Field 데이터
    
    if nargin < 4
        filter_param = 3;  % 기본 윈도우 크기
    end
    
    fprintf('Near-Field 데이터 필터링 중 (%s 필터)...\n', filter_type);
    
    data_nf_filtered = data_nf;
    
    switch lower(coord_type)
        case 'cylindrical'
            phi_unique = unique(data_nf.phi);
            z_unique = unique(data_nf.z);
            N_phi = length(phi_unique);
            N_z = length(z_unique);
            
            % 데이터를 격자 형태로 변환
            E_grid = zeros(N_phi, N_z, 3);
            for i = 1:length(data_nf.phi)
                [~, phi_idx] = min(abs(phi_unique - data_nf.phi(i)));
                [~, z_idx] = min(abs(z_unique - data_nf.z(i)));
                E_grid(phi_idx, z_idx, :) = data_nf.E(i, :);
            end
            
        case 'spherical'
            theta_unique = unique(data_nf.theta);
            phi_unique = unique(data_nf.phi);
            N_theta = length(theta_unique);
            N_phi = length(phi_unique);
            
            % 데이터를 격자 형태로 변환
            E_grid = zeros(N_phi, N_theta, 3);
            for i = 1:length(data_nf.theta)
                [~, theta_idx] = min(abs(theta_unique - data_nf.theta(i)));
                [~, phi_idx] = min(abs(phi_unique - data_nf.phi(i)));
                E_grid(phi_idx, theta_idx, :) = data_nf.E(i, :);
            end
            
        otherwise
            error('유효하지 않은 좌표계입니다.');
    end
    
    % 필터 적용
    E_grid_filtered = zeros(size(E_grid));
    
    for comp = 1:3
        E_real = real(E_grid(:,:,comp));
        E_imag = imag(E_grid(:,:,comp));
        
        switch lower(filter_type)
            case 'median'
                E_real_filtered = medfilt2(E_real, [filter_param, filter_param]);
                E_imag_filtered = medfilt2(E_imag, [filter_param, filter_param]);
                
            case 'gaussian'
                % 가우시안 커널 생성
                sigma = filter_param;
                kernel_size = ceil(3 * sigma) * 2 + 1;
                [X, Y] = meshgrid(-(kernel_size-1)/2:(kernel_size-1)/2);
                kernel = exp(-(X.^2 + Y.^2) / (2 * sigma^2));
                kernel = kernel / sum(kernel(:));
                
                E_real_filtered = conv2(E_real, kernel, 'same');
                E_imag_filtered = conv2(E_imag, kernel, 'same');
                
            case 'moving_average'
                % 이동 평균 커널
                kernel_size = filter_param;
                kernel = ones(kernel_size) / (kernel_size^2);
                
                E_real_filtered = conv2(E_real, kernel, 'same');
                E_imag_filtered = conv2(E_imag, kernel, 'same');
                
            otherwise
                warning('알 수 없는 필터 종류: %s. 필터링을 건너뜁니다.', filter_type);
                E_real_filtered = E_real;
                E_imag_filtered = E_imag;
        end
        
        E_grid_filtered(:,:,comp) = E_real_filtered + 1j * E_imag_filtered;
    end
    
    % 격자 데이터를 벡터로 변환
    switch lower(coord_type)
        case 'cylindrical'
            for i = 1:length(data_nf.phi)
                [~, phi_idx] = min(abs(phi_unique - data_nf.phi(i)));
                [~, z_idx] = min(abs(z_unique - data_nf.z(i)));
                data_nf_filtered.E(i, :) = squeeze(E_grid_filtered(phi_idx, z_idx, :))';
            end
            
        case 'spherical'
            for i = 1:length(data_nf.theta)
                [~, theta_idx] = min(abs(theta_unique - data_nf.theta(i)));
                [~, phi_idx] = min(abs(phi_unique - data_nf.phi(i)));
                data_nf_filtered.E(i, :) = squeeze(E_grid_filtered(phi_idx, theta_idx, :))';
            end
    end
    
    fprintf('필터링 완료\n');
end

%% 위상 언래핑
function data_nf_unwrapped = unwrapPhase(data_nf, coord_type)
    % Near-Field 데이터 위상 언래핑
    %
    % 입력:
    %   data_nf    - 원본 Near-Field 데이터
    %   coord_type - 좌표계 종류 ('cylindrical' 또는 'spherical')
    %
    % 출력:
    %   data_nf_unwrapped - 위상 언래핑된 Near-Field 데이터
    
    fprintf('위상 언래핑 수행 중...\n');
    
    data_nf_unwrapped = data_nf;
    
    switch lower(coord_type)
        case 'cylindrical'
            phi_unique = unique(data_nf.phi);
            z_unique = unique(data_nf.z);
            N_phi = length(phi_unique);
            N_z = length(z_unique);
            
            for comp = 1:3
                % 격자 형태로 변환
                E_grid = zeros(N_phi, N_z);
                for i = 1:length(data_nf.phi)
                    [~, phi_idx] = min(abs(phi_unique - data_nf.phi(i)));
                    [~, z_idx] = min(abs(z_unique - data_nf.z(i)));
                    E_grid(phi_idx, z_idx) = data_nf.E(i, comp);
                end
                
                % 크기와 위상 분리
                E_mag = abs(E_grid);
                E_phase = angle(E_grid);
                
                % 각 행(z 방향)에 대해 위상 언래핑
                for j = 1:N_z
                    E_phase(:, j) = unwrap(E_phase(:, j));
                end
                
                % 각 열(phi 방향)에 대해 위상 언래핑
                for i = 1:N_phi
                    E_phase(i, :) = unwrap(E_phase(i, :));
                end
                
                % 복소수로 재구성
                E_grid_unwrapped = E_mag .* exp(1j * E_phase);
                
                % 벡터로 변환
                for i = 1:length(data_nf.phi)
                    [~, phi_idx] = min(abs(phi_unique - data_nf.phi(i)));
                    [~, z_idx] = min(abs(z_unique - data_nf.z(i)));
                    data_nf_unwrapped.E(i, comp) = E_grid_unwrapped(phi_idx, z_idx);
                end
            end
            
        case 'spherical'
            theta_unique = unique(data_nf.theta);
            phi_unique = unique(data_nf.phi);
            N_theta = length(theta_unique);
            N_phi = length(phi_unique);
            
            for comp = 1:3
                % 격자 형태로 변환
                E_grid = zeros(N_phi, N_theta);
                for i = 1:length(data_nf.theta)
                    [~, theta_idx] = min(abs(theta_unique - data_nf.theta(i)));
                    [~, phi_idx] = min(abs(phi_unique - data_nf.phi(i)));
                    E_grid(phi_idx, theta_idx) = data_nf.E(i, comp);
                end
                
                % 크기와 위상 분리
                E_mag = abs(E_grid);
                E_phase = angle(E_grid);
                
                % 2D 위상 언래핑 (간단한 방법)
                for j = 1:N_theta
                    E_phase(:, j) = unwrap(E_phase(:, j));
                end
                
                for i = 1:N_phi
                    E_phase(i, :) = unwrap(E_phase(i, :));
                end
                
                % 복소수로 재구성
                E_grid_unwrapped = E_mag .* exp(1j * E_phase);
                
                % 벡터로 변환
                for i = 1:length(data_nf.theta)
                    [~, theta_idx] = min(abs(theta_unique - data_nf.theta(i)));
                    [~, phi_idx] = min(abs(phi_unique - data_nf.phi(i)));
                    data_nf_unwrapped.E(i, comp) = E_grid_unwrapped(phi_idx, theta_idx);
                end
            end
            
        otherwise
            error('유효하지 않은 좌표계입니다.');
    end
    
    fprintf('위상 언래핑 완료\n');
end

%% 좌표계 변환 함수
function [x, y, z] = cylindricalToCartesian(r, phi, z_cyl)
    % 원통형 좌표를 직교 좌표로 변환
    %
    % 입력:
    %   r     - 반경
    %   phi   - 방위각 (rad)
    %   z_cyl - z 좌표
    %
    % 출력:
    %   x, y, z - 직교 좌표
    
    x = r .* cos(phi);
    y = r .* sin(phi);
    z = z_cyl;
end

function [r, phi, z_cyl] = cartesianToCylindrical(x, y, z)
    % 직교 좌표를 원통형 좌표로 변환
    %
    % 입력:
    %   x, y, z - 직교 좌표
    %
    % 출력:
    %   r     - 반경
    %   phi   - 방위각 (rad)
    %   z_cyl - z 좌표
    
    r = sqrt(x.^2 + y.^2);
    phi = atan2(y, x);
    phi(phi < 0) = phi(phi < 0) + 2 * pi;
    z_cyl = z;
end

function [x, y, z] = sphericalToCartesian(r, theta, phi)
    % 구형 좌표를 직교 좌표로 변환
    %
    % 입력:
    %   r     - 반경
    %   theta - 천정각 (rad)
    %   phi   - 방위각 (rad)
    %
    % 출력:
    %   x, y, z - 직교 좌표
    
    x = r .* sin(theta) .* cos(phi);
    y = r .* sin(theta) .* sin(phi);
    z = r .* cos(theta);
end

function [r, theta, phi] = cartesianToSpherical(x, y, z)
    % 직교 좌표를 구형 좌표로 변환
    %
    % 입력:
    %   x, y, z - 직교 좌표
    %
    % 출력:
    %   r     - 반경
    %   theta - 천정각 (rad)
    %   phi   - 방위각 (rad)
    
    r = sqrt(x.^2 + y.^2 + z.^2);
    theta = acos(z ./ (r + eps));
    phi = atan2(y, x);
    phi(phi < 0) = phi(phi < 0) + 2 * pi;
end

%% 전계 벡터 좌표 변환
function [Ex, Ey, Ez] = cylindricalEFieldToCartesian(Er, Ephi, Ez_cyl, phi)
    % 원통형 좌표계 전계를 직교 좌표계로 변환
    %
    % 입력:
    %   Er, Ephi, Ez_cyl - 원통형 좌표계 전계 성분
    %   phi              - 방위각 (rad)
    %
    % 출력:
    %   Ex, Ey, Ez - 직교 좌표계 전계 성분
    
    Ex = Er .* cos(phi) - Ephi .* sin(phi);
    Ey = Er .* sin(phi) + Ephi .* cos(phi);
    Ez = Ez_cyl;
end

function [Er, Ephi, Ez_cyl] = cartesianEFieldToCylindrical(Ex, Ey, Ez, phi)
    % 직교 좌표계 전계를 원통형 좌표계로 변환
    %
    % 입력:
    %   Ex, Ey, Ez - 직교 좌표계 전계 성분
    %   phi        - 방위각 (rad)
    %
    % 출력:
    %   Er, Ephi, Ez_cyl - 원통형 좌표계 전계 성분
    
    Er = Ex .* cos(phi) + Ey .* sin(phi);
    Ephi = -Ex .* sin(phi) + Ey .* cos(phi);
    Ez_cyl = Ez;
end

function [Ex, Ey, Ez] = sphericalEFieldToCartesian(Er, Etheta, Ephi, theta, phi)
    % 구형 좌표계 전계를 직교 좌표계로 변환
    %
    % 입력:
    %   Er, Etheta, Ephi - 구형 좌표계 전계 성분
    %   theta            - 천정각 (rad)
    %   phi              - 방위각 (rad)
    %
    % 출력:
    %   Ex, Ey, Ez - 직교 좌표계 전계 성분
    
    Ex = Er .* sin(theta) .* cos(phi) + Etheta .* cos(theta) .* cos(phi) - Ephi .* sin(phi);
    Ey = Er .* sin(theta) .* sin(phi) + Etheta .* cos(theta) .* sin(phi) + Ephi .* cos(phi);
    Ez = Er .* cos(theta) - Etheta .* sin(theta);
end

function [Er, Etheta, Ephi] = cartesianEFieldToSpherical(Ex, Ey, Ez, theta, phi)
    % 직교 좌표계 전계를 구형 좌표계로 변환
    %
    % 입력:
    %   Ex, Ey, Ez - 직교 좌표계 전계 성분
    %   theta      - 천정각 (rad)
    %   phi        - 방위각 (rad)
    %
    % 출력:
    %   Er, Etheta, Ephi - 구형 좌표계 전계 성분
    
    Er = Ex .* sin(theta) .* cos(phi) + Ey .* sin(theta) .* sin(phi) + Ez .* cos(theta);
    Etheta = Ex .* cos(theta) .* cos(phi) + Ey .* cos(theta) .* sin(phi) - Ez .* sin(theta);
    Ephi = -Ex .* sin(phi) + Ey .* cos(phi);
end
```

---
##  종합 테스트 스크립트입니다.
```matlab
% test_nf2ff_complete.m
% NF2FFConverter 클래스 종합 테스트 스크립트
% GNU Octave 11.3.0 호환

clear all;
close all;
clc;

fprintf('========================================\n');
fprintf('NF2FFConverter 종합 테스트 시작\n');
fprintf('========================================\n\n');

%% 테스트 파라미터
frequency = 10e9;  % 10 GHz
c = 299792458;
lambda = c / frequency;
k0 = 2 * pi / lambda;

fprintf('테스트 파라미터:\n');
fprintf('  주파수: %.2f GHz\n', frequency / 1e9);
fprintf('  파장: %.4f m\n', lambda);
fprintf('  파수: %.4f rad/m\n', k0);
fprintf('\n');

%% 테스트 1: 원통형 좌표계 데이터 생성 및 FFT 변환
fprintf('----------------------------------------\n');
fprintf('테스트 1: 원통형 좌표계 FFT 변환\n');
fprintf('----------------------------------------\n');

% 측정 파라미터
r0 = 0.5;
N_phi = 64;
M_z = 128;
z_range = linspace(-1, 1, M_z);
phi_range_nf = linspace(0, 2*pi - 2*pi/N_phi, N_phi);

% 격자 생성
[PHI, Z] = meshgrid(phi_range_nf, z_range);
PHI = PHI';
Z = Z';
PHI = PHI(:);
Z = Z(:);
R = r0 * ones(size(PHI));

% 다이폴 안테나 Near-Field 모델
theta_equiv = atan2(r0 * ones(size(Z)), Z);
r_dist = sqrt(r0^2 + Z.^2);
E_theta = sin(theta_equiv) .* exp(-1j * k0 * r_dist) ./ r_dist;
E_phi = 0.5 * E_theta .* exp(1j * PHI);
E_z = cos(theta_equiv) .* exp(-1j * k0 * r_dist) ./ r_dist;

% Near-Field 데이터 구조체
data_nf_cyl.r = R;
data_nf_cyl.phi = PHI;
data_nf_cyl.z = Z;
data_nf_cyl.E = [zeros(size(E_phi)), E_phi, E_z];

fprintf('  데이터 생성 완료: %d 포인트\n', length(R));

% NF2FFConverter 객체 생성
converter_cyl = NF2FFConverter(data_nf_cyl, frequency);

% Far-Field 변환
theta_range_ff = linspace(0.1, pi - 0.1, 91);
phi_range_ff = linspace(0, 2*pi - 2*pi/36, 36);

tic;
data_ff_cyl = converter_cyl.transformCylindricalFFT(theta_range_ff, phi_range_ff, 'hamming');
elapsed_cyl = toc;

fprintf('  FFT 변환 완료: %.2f 초\n', elapsed_cyl);
fprintf('  Far-Field 포인트 수: %d\n', length(data_ff_cyl.theta));

% 결과 플롯
figure(1);
converter_cyl.plotPhiCut(data_ff_cyl, 0, true, true);
title('테스트 1: 원통형 FFT 변환 - Phi = 0도 컷');

fprintf('테스트 1 완료\n\n');

%% 테스트 2: 구형 좌표계 데이터 생성 및 변환
fprintf('----------------------------------------\n');
fprintf('테스트 2: 구형 좌표계 변환\n');
fprintf('----------------------------------------\n');

% 측정 파라미터
r0_sph = 0.5;
N_theta_nf = 37;
N_phi_nf = 72;
theta_range_nf = linspace(0.1, pi - 0.1, N_theta_nf);
phi_range_nf_sph = linspace(0, 2*pi - 2*pi/N_phi_nf, N_phi_nf);

% 격자 생성
[THETA_nf, PHI_nf] = meshgrid(theta_range_nf, phi_range_nf_sph);
THETA_nf = THETA_nf(:);
PHI_nf = PHI_nf(:);
R_nf = r0_sph * ones(size(THETA_nf));

% 다이폴 안테나 모델
E_theta_sph = sin(THETA_nf) .* exp(-1j * k0 * r0_sph);
E_phi_sph = 0.2 * sin(THETA_nf) .* cos(PHI_nf) .* exp(-1j * k0 * r0_sph);
E_r_sph = zeros(size(THETA_nf));

% Near-Field 데이터 구조체
data_nf_sph.r = R_nf;
data_nf_sph.theta = THETA_nf;
data_nf_sph.phi = PHI_nf;
data_nf_sph.E = [E_r_sph, E_theta_sph, E_phi_sph];

fprintf('  데이터 생성 완료: %d 포인트\n', length(R_nf));

% NF2FFConverter 객체 생성
converter_sph = NF2FFConverter(data_nf_sph, frequency);

% Far-Field 변환
theta_range_ff_sph = linspace(0.1, pi - 0.1, 37);
phi_range_ff_sph = linspace(0, 2*pi - 2*pi/36, 36);

tic;
data_ff_sph = converter_sph.transformSphericalManual(theta_range_ff_sph, phi_range_ff_sph);
elapsed_sph = toc;

fprintf('  구형 변환 완료: %.2f 초\n', elapsed_sph);
fprintf('  Far-Field 포인트 수: %d\n', length(data_ff_sph.theta));

% 결과 플롯
figure(2);
converter_sph.plotPhiCut(data_ff_sph, 0, true, true);
title('테스트 2: 구형 변환 - Phi = 0도 컷');

figure(3);
converter_sph.plot2DContour(data_ff_sph, true, true);
title('테스트 2: 구형 변환 - 2D 등고선');

fprintf('테스트 2 완료\n\n');

%% 테스트 3: 데이터 유효성 검사
fprintf('----------------------------------------\n');
fprintf('테스트 3: 데이터 유효성 검사\n');
fprintf('----------------------------------------\n');

isValid_cyl = validateNFData(data_nf_cyl, 'cylindrical');
fprintf('\n');
isValid_sph = validateNFData(data_nf_sph, 'spherical');

fprintf('\n테스트 3 완료\n\n');

%% 테스트 4: 빔폭 및 사이드로브 레벨 계산
fprintf('----------------------------------------\n');
fprintf('테스트 4: 빔폭 및 사이드로브 레벨 계산\n');
fprintf('----------------------------------------\n');

[hpbw, fnbw] = calculateBeamwidth(data_ff_sph, pi/2);
fprintf('\n');
[sll, sll_angle] = calculateSidelobeLevel(data_ff_sph, pi/2);

fprintf('\n테스트 4 완료\n\n');

%% 테스트 5: 지향성 계산
fprintf('----------------------------------------\n');
fprintf('테스트 5: 지향성 계산\n');
fprintf('----------------------------------------\n');

D = calculateDirectivity(data_ff_sph);

fprintf('\n테스트 5 완료\n\n');

%% 테스트 6: 데이터 필터링
fprintf('----------------------------------------\n');
fprintf('테스트 6: 데이터 필터링\n');
fprintf('----------------------------------------\n');

% 노이즈 추가
data_nf_noisy = data_nf_sph;
noise_level = 0.1;
noise = noise_level * (randn(size(data_nf_sph.E)) + 1j * randn(size(data_nf_sph.E)));
data_nf_noisy.E = data_nf_sph.E + noise;

fprintf('  노이즈 추가 완료 (레벨: %.1f%%)\n', noise_level * 100);

% 가우시안 필터 적용
data_nf_filtered = filterNFData(data_nf_noisy, 'spherical', 'gaussian', 1.5);

fprintf('\n테스트 6 완료\n\n');

%% 테스트 7: 데이터 리샘플링
fprintf('----------------------------------------\n');
fprintf('테스트 7: 데이터 리샘플링\n');
fprintf('----------------------------------------\n');

new_samples = [73, 144];  % 새로운 샘플 수 [N_theta, N_phi]
data_nf_resampled = resampleNFData(data_nf_sph, 'spherical', new_samples);

fprintf('\n테스트 7 완료\n\n');

%% 테스트 8: 위상 언래핑
fprintf('----------------------------------------\n');
fprintf('테스트 8: 위상 언래핑\n');
fprintf('----------------------------------------\n');

data_nf_unwrapped = unwrapPhase(data_nf_sph, 'spherical');

fprintf('\n테스트 8 완료\n\n');

%% 테스트 9: 좌표 변환
fprintf('----------------------------------------\n');
fprintf('테스트 9: 좌표 변환\n');
fprintf('----------------------------------------\n');

% 테스트 좌표
r_test = 1.0;
theta_test = pi/4;
phi_test = pi/3;

% 구형 -> 직교
[x, y, z] = sphericalToCartesian(r_test, theta_test, phi_test);
fprintf('  구형 좌표 (r=%.2f, theta=%.2f rad, phi=%.2f rad)\n', r_test, theta_test, phi_test);
fprintf('  -> 직교 좌표 (x=%.4f, y=%.4f, z=%.4f)\n', x, y, z);

% 직교 -> 구형 (역변환 검증)
[r_back, theta_back, phi_back] = cartesianToSpherical(x, y, z);
fprintf('  -> 구형 좌표 역변환 (r=%.4f, theta=%.4f rad, phi=%.4f rad)\n', r_back, theta_back, phi_back);

% 오차 계산
error_r = abs(r_test - r_back);
error_theta = abs(theta_test - theta_back);
error_phi = abs(phi_test - phi_back);
fprintf('  역변환 오차: r=%.2e, theta=%.2e, phi=%.2e\n', error_r, error_theta, error_phi);

fprintf('\n테스트 9 완료\n\n');

%% 테스트 10: 전계 좌표 변환
fprintf('----------------------------------------\n');
fprintf('테스트 10: 전계 좌표 변환\n');
fprintf('----------------------------------------\n');

% 테스트 전계 (구형 좌표계)
Er_test = 1.0 + 0.5j;
Etheta_test = 0.8 - 0.3j;
Ephi_test = 0.2 + 0.1j;

% 구형 -> 직교
[Ex, Ey, Ez] = sphericalEFieldToCartesian(Er_test, Etheta_test, Ephi_test, theta_test, phi_test);
fprintf('  구형 좌표계 전계: Er=%.2f%+.2fj, Etheta=%.2f%+.2fj, Ephi=%.2f%+.2fj\n', ...
        real(Er_test), imag(Er_test), real(Etheta_test), imag(Etheta_test), ...
        real(Ephi_test), imag(Ephi_test));
fprintf('  -> 직교 좌표계 전계: Ex=%.4f%+.4fj, Ey=%.4f%+.4fj, Ez=%.4f%+.4fj\n', ...
        real(Ex), imag(Ex), real(Ey), imag(Ey), real(Ez), imag(Ez));

% 직교 -> 구형 (역변환 검증)
[Er_back, Etheta_back, Ephi_back] = cartesianEFieldToSpherical(Ex, Ey, Ez, theta_test, phi_test);
fprintf('  -> 구형 좌표계 역변환: Er=%.4f%+.4fj, Etheta=%.4f%+.4fj, Ephi=%.4f%+.4fj\n', ...
        real(Er_back), imag(Er_back), real(Etheta_back), imag(Etheta_back), ...
        real(Ephi_back), imag(Ephi_back));

% 오차 계산
error_Er = abs(Er_test - Er_back);
error_Etheta = abs(Etheta_test - Etheta_back);
error_Ephi = abs(Ephi_test - Ephi_back);
fprintf('  역변환 오차: Er=%.2e, Etheta=%.2e, Ephi=%.2e\n', error_Er, error_Etheta, error_Ephi);

fprintf('\n테스트 10 완료\n\n');

%% 테스트 11: 데이터 저장 및 로드
fprintf('----------------------------------------\n');
fprintf('테스트 11: 데이터 저장 및 로드\n');
fprintf('----------------------------------------\n');

% Far-Field 데이터 저장
test_filename = 'test_ff_data.txt';
NF2FFConverter.saveFFData(test_filename, data_ff_sph);
fprintf('  데이터 저장 완료: %s\n', test_filename);

% 파일 크기 확인
file_info = dir(test_filename);
if ~isempty(file_info)
    fprintf('  파일 크기: %.2f KB\n', file_info.bytes / 1024);
end

% CSV 형식으로 저장
csv_filename = 'test_ff_data.csv';
saveFFDataToCSV(csv_filename, data_ff_sph);
fprintf('  CSV 데이터 저장 완료: %s\n', csv_filename);

fprintf('\n테스트 11 완료\n\n');

%% 테스트 12: 3D 패턴 플롯
fprintf('----------------------------------------\n');
fprintf('테스트 12: 3D 패턴 플롯\n');
fprintf('----------------------------------------\n');

figure(4);
converter_sph.plot3DPattern(data_ff_sph, true, false);
title('테스트 12: 3D 방사 패턴');

fprintf('  3D 패턴 플롯 생성 완료\n');
fprintf('\n테스트 12 완료\n\n');

%% 테스트 13: 극좌표 패턴 플롯
fprintf('----------------------------------------\n');
fprintf('테스트 13: 극좌표 패턴 플롯\n');
fprintf('----------------------------------------\n');

plotPolarPattern(data_ff_sph, pi/2, true);
title('테스트 13: 극좌표 패턴 (Theta = 90도)');

fprintf('  극좌표 패턴 플롯 생성 완료\n');
fprintf('\n테스트 13 완료\n\n');

%% 테스트 결과 요약
fprintf('========================================\n');
fprintf('테스트 결과 요약\n');
fprintf('========================================\n');
fprintf('테스트 1 (원통형 FFT 변환): 완료\n');
fprintf('테스트 2 (구형 변환): 완료\n');
fprintf('테스트 3 (데이터 유효성 검사): 완료\n');
fprintf('테스트 4 (빔폭/사이드로브): 완료\n');
fprintf('테스트 5 (지향성 계산): 완료\n');
fprintf('테스트 6 (데이터 필터링): 완료\n');
fprintf('테스트 7 (데이터 리샘플링): 완료\n');
fprintf('테스트 8 (위상 언래핑): 완료\n');
fprintf('테스트 9 (좌표 변환): 완료\n');
fprintf('테스트 10 (전계 좌표 변환): 완료\n');
fprintf('테스트 11 (데이터 저장/로드): 완료\n');
fprintf('테스트 12 (3D 패턴 플롯): 완료\n');
fprintf('테스트 13 (극좌표 패턴 플롯): 완료\n');
fprintf('\n');
fprintf('모든 테스트가 성공적으로 완료되었습니다.\n');
fprintf('========================================\n');

%% 임시 파일 정리
fprintf('\n임시 파일 정리 중...\n');
if exist(test_filename, 'file')
    delete(test_filename);
    fprintf('  %s 삭제됨\n', test_filename);
end
if exist(csv_filename, 'file')
    delete(csv_filename);
    fprintf('  %s 삭제됨\n', csv_filename);
end
fprintf('정리 완료\n');
```

---
## 실제 측정 데이터 형식에 맞는 데이터 파서 함수들
```matlab
% nf2ff_data_parsers.m
% 다양한 측정 장비 데이터 형식 파서
% GNU Octave 11.3.0 호환

%% NSI (Nearfield Systems Inc.) 데이터 파서
function data_nf = parseNSIData(filename, coord_type)
    % NSI 측정 장비 데이터 파일 파싱
    %
    % 입력:
    %   filename   - NSI 데이터 파일 경로
    %   coord_type - 좌표계 종류 ('cylindrical' 또는 'spherical')
    %
    % 출력:
    %   data_nf    - Near-Field 데이터 구조체
    
    fprintf('NSI 데이터 파일 로딩: %s\n', filename);
    
    fid = fopen(filename, 'r');
    if fid == -1
        error('파일을 열 수 없습니다: %s', filename);
    end
    
    % 헤더 정보 읽기
    header_lines = 0;
    while ~feof(fid)
        line = fgetl(fid);
        if ischar(line) && ~isempty(line)
            if line(1) ~= '#' && line(1) ~= '!'
                break;
            end
            header_lines = header_lines + 1;
        end
    end
    
    % 파일 처음으로 이동
    frewind(fid);
    
    % 헤더 스킵
    for i = 1:header_lines
        fgetl(fid);
    end
    
    % 데이터 읽기
    raw_data = [];
    while ~feof(fid)
        line = fgetl(fid);
        if ischar(line) && ~isempty(strtrim(line))
            values = str2num(line);
            if ~isempty(values)
                raw_data = [raw_data; values];
            end
        end
    end
    
    fclose(fid);
    
    % 데이터 구조체 생성
    switch lower(coord_type)
        case 'cylindrical'
            % NSI 원통형: phi(deg), z(m), amp_phi(dB), phase_phi(deg), amp_z(dB), phase_z(deg)
            data_nf.phi = raw_data(:, 1) * pi / 180;
            data_nf.z = raw_data(:, 2);
            
            % 대표 반경 (파일에서 읽거나 기본값 사용)
            data_nf.r = ones(size(data_nf.phi)) * 0.5;
            
            % dB/deg를 복소수로 변환
            amp_phi = 10.^(raw_data(:, 3) / 20);
            phase_phi = raw_data(:, 4) * pi / 180;
            Ephi = amp_phi .* exp(1j * phase_phi);
            
            amp_z = 10.^(raw_data(:, 5) / 20);
            phase_z = raw_data(:, 6) * pi / 180;
            Ez = amp_z .* exp(1j * phase_z);
            
            data_nf.E = [zeros(size(Ephi)), Ephi, Ez];
            
        case 'spherical'
            % NSI 구형: theta(deg), phi(deg), amp_theta(dB), phase_theta(deg), amp_phi(dB), phase_phi(deg)
            data_nf.theta = raw_data(:, 1) * pi / 180;
            data_nf.phi = raw_data(:, 2) * pi / 180;
            
            % 대표 반경
            data_nf.r = ones(size(data_nf.theta)) * 0.5;
            
            % dB/deg를 복소수로 변환
            amp_theta = 10.^(raw_data(:, 3) / 20);
            phase_theta = raw_data(:, 4) * pi / 180;
            Etheta = amp_theta .* exp(1j * phase_theta);
            
            amp_phi = 10.^(raw_data(:, 5) / 20);
            phase_phi = raw_data(:, 6) * pi / 180;
            Ephi = amp_phi .* exp(1j * phase_phi);
            
            data_nf.E = [zeros(size(Etheta)), Etheta, Ephi];
            
        otherwise
            error('유효하지 않은 좌표계입니다.');
    end
    
    fprintf('  데이터 로딩 완료: %d 포인트\n', length(data_nf.r));
end

%% TICRA GRASP 데이터 파서
function data_nf = parseGRASPData(filename)
    % TICRA GRASP 소프트웨어 출력 데이터 파싱
    %
    % 입력:
    %   filename - GRASP 데이터 파일 경로
    %
    % 출력:
    %   data_nf  - Near-Field 데이터 구조체
    
    fprintf('GRASP 데이터 파일 로딩: %s\n', filename);
    
    fid = fopen(filename, 'r');
    if fid == -1
        error('파일을 열 수 없습니다: %s', filename);
    end
    
    % 파일 형식 감지 및 헤더 파싱
    line = fgetl(fid);
    
    % GRASP cut 파일 형식
    if contains(line, 'cut')
        % Cut 파일 파싱
        data_nf = parseGRASPCutFile(fid);
    else
        % Grid 파일 파싱
        frewind(fid);
        data_nf = parseGRASPGridFile(fid);
    end
    
    fclose(fid);
    fprintf('  데이터 로딩 완료: %d 포인트\n', length(data_nf.r));
end

function data_nf = parseGRASPCutFile(fid)
    % GRASP Cut 파일 파싱 (내부 함수)
    
    % 헤더 정보 읽기
    header_info = struct();
    
    while ~feof(fid)
        line = fgetl(fid);
        if ~isempty(line) && line(1) ~= ' '
            % 데이터 시작
            break;
        end
        
        % 헤더 파싱
        if contains(line, 'NCOMP')
            header_info.ncomp = sscanf(line, ' NCOMP %d');
        elseif contains(line, 'ICOMP')
            header_info.icomp = sscanf(line, ' ICOMP %d');
        elseif contains(line, 'NCUT')
            header_info.ncut = sscanf(line, ' NCUT %d');
        end
    end
    
    % 데이터 읽기
    raw_data = [];
    while ~feof(fid)
        line = fgetl(fid);
        if ischar(line) && ~isempty(strtrim(line))
            values = str2num(line);
            if ~isempty(values)
                raw_data = [raw_data; values];
            end
        end
    end
    
    % 구형 좌표계 데이터로 변환
    n_points = size(raw_data, 1);
    data_nf.r = ones(n_points, 1) * 1.0;  % 기본 반경
    data_nf.theta = raw_data(:, 1) * pi / 180;
    data_nf.phi = zeros(n_points, 1);  % cut 파일은 단일 phi
    
    % 전계 성분
    if size(raw_data, 2) >= 5
        Etheta = raw_data(:, 2) + 1j * raw_data(:, 3);
        Ephi = raw_data(:, 4) + 1j * raw_data(:, 5);
    else
        Etheta = raw_data(:, 2);
        Ephi = raw_data(:, 3);
    end
    
    data_nf.E = [zeros(n_points, 1), Etheta, Ephi];
end

function data_nf = parseGRASPGridFile(fid)
    % GRASP Grid 파일 파싱 (내부 함수)
    
    % 헤더 읽기
    line = fgetl(fid);  % 첫 번째 줄: KTYPE
    ktype = sscanf(line, '%d');
    
    line = fgetl(fid);  % 두 번째 줄: NSET, ICOMP, NCOMP, IGRID
    params = sscanf(line, '%d %d %d %d');
    
    line = fgetl(fid);  % 세 번째 줄: IX, IY
    grid_size = sscanf(line, '%d %d');
    nx = grid_size(1);
    ny = grid_size(2);
    
    line = fgetl(fid);  % 네 번째 줄: XS, YS, XE, YE
    ranges = sscanf(line, '%f %f %f %f');
    
    % 격자 생성
    x_range = linspace(ranges(1), ranges(3), nx);
    y_range = linspace(ranges(2), ranges(4), ny);
    [X, Y] = meshgrid(x_range, y_range);
    
    % 데이터 읽기
    raw_data = [];
    while ~feof(fid)
        line = fgetl(fid);
        if ischar(line) && ~isempty(strtrim(line))
            values = str2num(line);
            if ~isempty(values)
                raw_data = [raw_data; values];
            end
        end
    end
    
    % 구형 좌표로 변환 (u-v 좌표계 가정)
    theta = asin(sqrt(X(:).^2 + Y(:).^2));
    phi = atan2(Y(:), X(:));
    phi(phi < 0) = phi(phi < 0) + 2 * pi;
    
    n_points = length(theta);
    data_nf.r = ones(n_points, 1);
    data_nf.theta = theta;
    data_nf.phi = phi;
    
    % 전계 데이터
    if size(raw_data, 1) == n_points
        if size(raw_data, 2) >= 4
            Etheta = raw_data(:, 1) + 1j * raw_data(:, 2);
            Ephi = raw_data(:, 3) + 1j * raw_data(:, 4);
        else
            Etheta = raw_data(:, 1);
            Ephi = raw_data(:, 2);
        end
        data_nf.E = [zeros(n_points, 1), Etheta, Ephi];
    else
        warning('데이터 크기 불일치');
        data_nf.E = zeros(n_points, 3);
    end
end

%% FEKO 데이터 파서
function data_nf = parseFEKOData(filename)
    % FEKO 시뮬레이션 출력 데이터 파싱
    %
    % 입력:
    %   filename - FEKO .ffe 또는 .out 파일 경로
    %
    % 출력:
    %   data_nf  - Near-Field 데이터 구조체
    
    fprintf('FEKO 데이터 파일 로딩: %s\n', filename);
    
    fid = fopen(filename, 'r');
    if fid == -1
        error('파일을 열 수 없습니다: %s', filename);
    end
    
    % 파일 확장자 확인
    [~, ~, ext] = fileparts(filename);
    
    if strcmpi(ext, '.ffe')
        data_nf = parseFEKOFFEFile(fid);
    else
        data_nf = parseFEKOOutFile(fid);
    end
    
    fclose(fid);
    fprintf('  데이터 로딩 완료: %d 포인트\n', length(data_nf.r));
end

function data_nf = parseFEKOFFEFile(fid)
    % FEKO FFE 파일 파싱 (내부 함수)
    
    % 헤더 스킵
    while ~feof(fid)
        line = fgetl(fid);
        if ischar(line) && ~isempty(line)
            if line(1) ~= '#'
                break;
            end
        end
    end
    
    % 데이터 읽기
    raw_data = [];
    
    % 이미 첫 데이터 줄을 읽었으므로 처리
    values = str2num(line);
    if ~isempty(values)
        raw_data = [raw_data; values];
    end
    
    while ~feof(fid)
        line = fgetl(fid);
        if ischar(line) && ~isempty(strtrim(line)) && line(1) ~= '#'
            values = str2num(line);
            if ~isempty(values)
                raw_data = [raw_data; values];
            end
        end
    end
    
    % FEKO FFE 형식: Theta, Phi, Re(Etheta), Im(Etheta), Re(Ephi), Im(Ephi), Directivity
    n_points = size(raw_data, 1);
    
    data_nf.theta = raw_data(:, 1) * pi / 180;
    data_nf.phi = raw_data(:, 2) * pi / 180;
    data_nf.r = ones(n_points, 1);  % Far-field 데이터이므로 단위 반경
    
    if size(raw_data, 2) >= 6
        Etheta = raw_data(:, 3) + 1j * raw_data(:, 4);
        Ephi = raw_data(:, 5) + 1j * raw_data(:, 6);
    else
        Etheta = raw_data(:, 3);
        Ephi = raw_data(:, 4);
    end
    
    data_nf.E = [zeros(n_points, 1), Etheta, Ephi];
    
    % 지향성 정보가 있으면 저장
    if size(raw_data, 2) >= 7
        data_nf.directivity = raw_data(:, 7);
    end
end

function data_nf = parseFEKOOutFile(fid)
    % FEKO OUT 파일 파싱 (내부 함수)
    
    % Near-Field 또는 Far-Field 섹션 찾기
    found_section = false;
    
    while ~feof(fid)
        line = fgetl(fid);
        if ischar(line)
            if contains(line, 'NEAR FIELD') || contains(line, 'FAR FIELD')
                found_section = true;
                break;
            end
        end
    end
    
    if ~found_section
        error('FEKO 출력 파일에서 필드 데이터 섹션을 찾을 수 없습니다.');
    end
    
    % 데이터 테이블 헤더 찾기
    while ~feof(fid)
        line = fgetl(fid);
        if ischar(line) && contains(line, 'THETA') && contains(line, 'PHI')
            break;
        end
    end
    
    % 구분선 스킵
    fgetl(fid);
    
    % 데이터 읽기
    raw_data = [];
    while ~feof(fid)
        line = fgetl(fid);
        if ischar(line) && ~isempty(strtrim(line))
            % 섹션 종료 체크
            if contains(line, '---') || contains(line, '***')
                break;
            end
            values = str2num(line);
            if ~isempty(values) && length(values) >= 4
                raw_data = [raw_data; values];
            end
        else
            break;
        end
    end
    
    n_points = size(raw_data, 1);
    
    data_nf.theta = raw_data(:, 1) * pi / 180;
    data_nf.phi = raw_data(:, 2) * pi / 180;
    data_nf.r = ones(n_points, 1);
    
    % 형식에 따라 전계 추출
    if size(raw_data, 2) >= 6
        Etheta = raw_data(:, 3) + 1j * raw_data(:, 4);
        Ephi = raw_data(:, 5) + 1j * raw_data(:, 6);
    else
        % 크기/위상 형식
        Etheta = raw_data(:, 3) .* exp(1j * raw_data(:, 4) * pi / 180);
        Ephi = raw_data(:, 5) .* exp(1j * raw_data(:, 6) * pi / 180);
    end
    
    data_nf.E = [zeros(n_points, 1), Etheta, Ephi];
end

%% CST Studio 데이터 파서
function data_nf = parseCSTData(filename)
    % CST Studio Suite 출력 데이터 파싱
    %
    % 입력:
    %   filename - CST 데이터 파일 경로
    %
    % 출력:
    %   data_nf  - Near-Field 데이터 구조체
    
    fprintf('CST 데이터 파일 로딩: %s\n', filename);
    
    fid = fopen(filename, 'r');
    if fid == -1
        error('파일을 열 수 없습니다: %s', filename);
    end
    
    % 헤더 스킵 (주석 라인)
    header_lines = 0;
    while ~feof(fid)
        pos = ftell(fid);
        line = fgetl(fid);
        if ischar(line) && ~isempty(line)
            if line(1) ~= '%' && line(1) ~= '#'
                fseek(fid, pos, 'bof');
                break;
            end
        end
        header_lines = header_lines + 1;
    end
    
    % 데이터 읽기
    raw_data = [];
    while ~feof(fid)
        line = fgetl(fid);
        if ischar(line) && ~isempty(strtrim(line))
            values = str2num(line);
            if ~isempty(values)
                raw_data = [raw_data; values];
            end
        end
    end
    
    fclose(fid);
    
    % CST 형식 감지 및 파싱
    n_cols = size(raw_data, 2);
    n_points = size(raw_data, 1);
    
    if n_cols >= 8
        % 전체 형식: Theta, Phi, Abs(Etheta), Phase(Etheta), Abs(Ephi), Phase(Ephi), Abs(Total), Directivity
        data_nf.theta = raw_data(:, 1) * pi / 180;
        data_nf.phi = raw_data(:, 2) * pi / 180;
        data_nf.r = ones(n_points, 1);
        
        Etheta = raw_data(:, 3) .* exp(1j * raw_data(:, 4) * pi / 180);
        Ephi = raw_data(:, 5) .* exp(1j * raw_data(:, 6) * pi / 180);
        
        data_nf.E = [zeros(n_points, 1), Etheta, Ephi];
        data_nf.Etotal = raw_data(:, 7);
        if n_cols >= 8
            data_nf.directivity = raw_data(:, 8);
        end
        
    elseif n_cols >= 6
        % 기본 형식: Theta, Phi, Re(Etheta), Im(Etheta), Re(Ephi), Im(Ephi)
        data_nf.theta = raw_data(:, 1) * pi / 180;
        data_nf.phi = raw_data(:, 2) * pi / 180;
        data_nf.r = ones(n_points, 1);
        
        Etheta = raw_data(:, 3) + 1j * raw_data(:, 4);
        Ephi = raw_data(:, 5) + 1j * raw_data(:, 6);
        
        data_nf.E = [zeros(n_points, 1), Etheta, Ephi];
        
    elseif n_cols >= 4
        % 간단 형식: Theta, Phi, Abs(E), Phase(E)
        data_nf.theta = raw_data(:, 1) * pi / 180;
        data_nf.phi = raw_data(:, 2) * pi / 180;
        data_nf.r = ones(n_points, 1);
        
        E_total = raw_data(:, 3) .* exp(1j * raw_data(:, 4) * pi / 180);
        
        data_nf.E = [zeros(n_points, 1), E_total, zeros(n_points, 1)];
    else
        error('인식되지 않는 CST 데이터 형식입니다.');
    end
    
    fprintf('  데이터 로딩 완료: %d 포인트\n', n_points);
end

%% HFSS 데이터 파서
function data_nf = parseHFSSData(filename)
    % Ansys HFSS 출력 데이터 파싱
    %
    % 입력:
    %   filename - HFSS 데이터 파일 경로 (.csv 또는 .txt)
    %
    % 출력:
    %   data_nf  - Near-Field 데이터 구조체
    
    fprintf('HFSS 데이터 파일 로딩: %s\n', filename);
    
    [~, ~, ext] = fileparts(filename);
    
    if strcmpi(ext, '.csv')
        data_nf = parseHFSSCSVFile(filename);
    else
        data_nf = parseHFSSTxtFile(filename);
    end
    
    fprintf('  데이터 로딩 완료: %d 포인트\n', length(data_nf.r));
end

function data_nf = parseHFSSCSVFile(filename)
    % HFSS CSV 파일 파싱
    
    fid = fopen(filename, 'r');
    if fid == -1
        error('파일을 열 수 없습니다: %s', filename);
    end
    
    % 헤더 읽기
    header_line = fgetl(fid);
    headers = strsplit(header_line, ',');
    
    % 열 인덱스 찾기
    theta_col = find(contains(lower(headers), 'theta'));
    phi_col = find(contains(lower(headers), 'phi'));
    
    % 전계 열 찾기
    etheta_re_col = find(contains(lower(headers), 'retheta') | contains(lower(headers), 're(etheta)'));
    etheta_im_col = find(contains(lower(headers), 'imtheta') | contains(lower(headers), 'im(etheta)'));
    ephi_re_col = find(contains(lower(headers), 'rephi') | contains(lower(headers), 're(ephi)'));
    ephi_im_col = find(contains(lower(headers), 'imphi') | contains(lower(headers), 'im(ephi)'));
    
    % 데이터 읽기
    raw_data = [];
    while ~feof(fid)
        line = fgetl(fid);
        if ischar(line) && ~isempty(strtrim(line))
            % 쉼표로 분리
            values_str = strsplit(line, ',');
            values = str2double(values_str);
            if ~any(isnan(values))
                raw_data = [raw_data; values];
            end
        end
    end
    
    fclose(fid);
    
    n_points = size(raw_data, 1);
    
    % 데이터 추출
    if ~isempty(theta_col) && ~isempty(phi_col)
        data_nf.theta = raw_data(:, theta_col(1)) * pi / 180;
        data_nf.phi = raw_data(:, phi_col(1)) * pi / 180;
    else
        error('Theta/Phi 열을 찾을 수 없습니다.');
    end
    
    data_nf.r = ones(n_points, 1);
    
    % 전계 추출
    if ~isempty(etheta_re_col) && ~isempty(etheta_im_col)
        Etheta = raw_data(:, etheta_re_col(1)) + 1j * raw_data(:, etheta_im_col(1));
    else
        Etheta = zeros(n_points, 1);
    end
    
    if ~isempty(ephi_re_col) && ~isempty(ephi_im_col)
        Ephi = raw_data(:, ephi_re_col(1)) + 1j * raw_data(:, ephi_im_col(1));
    else
        Ephi = zeros(n_points, 1);
    end
    
    data_nf.E = [zeros(n_points, 1), Etheta, Ephi];
end

function data_nf = parseHFSSTxtFile(filename)
    % HFSS TXT 파일 파싱
    
    fid = fopen(filename, 'r');
    if fid == -1
        error('파일을 열 수 없습니다: %s', filename);
    end
    
    % 헤더 스킵
    while ~feof(fid)
        line = fgetl(fid);
        if ischar(line) && ~isempty(line)
            values = str2num(line);
            if ~isempty(values)
                break;
            end
        end
    end
    
    % 데이터 읽기
    raw_data = [];
    if ~isempty(values)
        raw_data = [raw_data; values];
    end
    
    while ~feof(fid)
        line = fgetl(fid);
        if ischar(line) && ~isempty(strtrim(line))
            values = str2num(line);
            if ~isempty(values)
                raw_data = [raw_data; values];
            end
        end
    end
    
    fclose(fid);
    
    n_points = size(raw_data, 1);
    n_cols = size(raw_data, 2);
    
    % 형식 감지
    data_nf.theta = raw_data(:, 1) * pi / 180;
    data_nf.phi = raw_data(:, 2) * pi / 180;
    data_nf.r = ones(n_points, 1);
    
    if n_cols >= 6
        Etheta = raw_data(:, 3) + 1j * raw_data(:, 4);
        Ephi = raw_data(:, 5) + 1j * raw_data(:, 6);
    else
        Etheta = raw_data(:, 3);
        Ephi = raw_data(:, 4);
    end
    
    data_nf.E = [zeros(n_points, 1), Etheta, Ephi];
end

%% 범용 CSV 파서
function data_nf = parseGenericCSV(filename, format_spec)
    % 범용 CSV 데이터 파싱
    %
    % 입력:
    %   filename    - CSV 파일 경로
    %   format_spec - 형식 지정 구조체
    %       .coord_type    - 'cylindrical' 또는 'spherical'
    %       .angle_unit    - 'deg' 또는 'rad'
    %       .field_format  - 'complex', 'mag_phase', 'db_phase'
    %       .columns       - 열 매핑 (예: struct('theta', 1, 'phi', 2, ...))
    %       .delimiter     - 구분자 (기본: ',')
    %       .header_lines  - 헤더 줄 수 (기본: 1)
    %
    % 출력:
    %   data_nf  - Near-Field 데이터 구조체
    
    fprintf('범용 CSV 데이터 파일 로딩: %s\n', filename);
    
    % 기본값 설정
    if nargin < 2
        format_spec = struct();
    end
    
    if ~isfield(format_spec, 'coord_type')
        format_spec.coord_type = 'spherical';
    end
    if ~isfield(format_spec, 'angle_unit')
        format_spec.angle_unit = 'deg';
    end
    if ~isfield(format_spec, 'field_format')
        format_spec.field_format = 'complex';
    end
    if ~isfield(format_spec, 'delimiter')
        format_spec.delimiter = ',';
    end
    if ~isfield(format_spec, 'header_lines')
        format_spec.header_lines = 1;
    end
    
    % 파일 열기
    fid = fopen(filename, 'r');
    if fid == -1
        error('파일을 열 수 없습니다: %s', filename);
    end
    
    % 헤더 스킵
    for i = 1:format_spec.header_lines
        fgetl(fid);
    end
    
    % 데이터 읽기
    raw_data = [];
    while ~feof(fid)
        line = fgetl(fid);
        if ischar(line) && ~isempty(strtrim(line))
            % 구분자로 분리
            if strcmp(format_spec.delimiter, ',')
                values_str = strsplit(line, ',');
            elseif strcmp(format_spec.delimiter, '\t')
                values_str = strsplit(line, '\t');
            else
                values_str = strsplit(line, format_spec.delimiter);
            end
            values = str2double(values_str);
            if ~all(isnan(values))
                raw_data = [raw_data; values];
            end
        end
    end
    
    fclose(fid);
    
    n_points = size(raw_data, 1);
    
    % 열 매핑 적용
    if isfield(format_spec, 'columns')
        cols = format_spec.columns;
    else
        % 기본 열 매핑 (좌표계에 따라)
        if strcmp(format_spec.coord_type, 'cylindrical')
            cols.r = 1; cols.phi = 2; cols.z = 3;
            cols.Er_re = 4; cols.Er_im = 5;
            cols.Ephi_re = 6; cols.Ephi_im = 7;
            cols.Ez_re = 8; cols.Ez_im = 9;
        else
            cols.theta = 1; cols.phi = 2;
            cols.Etheta_re = 3; cols.Etheta_im = 4;
            cols.Ephi_re = 5; cols.Ephi_im = 6;
        end
    end
    
    % 좌표 추출
    switch lower(format_spec.coord_type)
        case 'cylindrical'
            if isfield(cols, 'r')
                data_nf.r = raw_data(:, cols.r);
            else
                data_nf.r = ones(n_points, 1) * 0.5;
            end
            
            data_nf.phi = raw_data(:, cols.phi);
            data_nf.z = raw_data(:, cols.z);
            
            % 각도 변환
            if strcmp(format_spec.angle_unit, 'deg')
                data_nf.phi = data_nf.phi * pi / 180;
            end
            
            % 전계 추출
            [Er, Ephi, Ez] = extractFieldComponents(raw_data, cols, format_spec, 'cylindrical');
            data_nf.E = [Er, Ephi, Ez];
            
        case 'spherical'
            data_nf.theta = raw_data(:, cols.theta);
            data_nf.phi = raw_data(:, cols.phi);
            
            if isfield(cols, 'r')
                data_nf.r = raw_data(:, cols.r);
            else
                data_nf.r = ones(n_points, 1);
            end
            
            % 각도 변환
            if strcmp(format_spec.angle_unit, 'deg')
                data_nf.theta = data_nf.theta * pi / 180;
                data_nf.phi = data_nf.phi * pi / 180;
            end
            
            % 전계 추출
            [Er, Etheta, Ephi] = extractFieldComponents(raw_data, cols, format_spec, 'spherical');
            data_nf.E = [Er, Etheta, Ephi];
            
        otherwise
            error('유효하지 않은 좌표계: %s', format_spec.coord_type);
    end
    
    fprintf('  데이터 로딩 완료: %d 포인트\n', n_points);
end

function [E1, E2, E3] = extractFieldComponents(raw_data, cols, format_spec, coord_type)
    % 전계 성분 추출 (내부 함수)
    
    n_points = size(raw_data, 1);
    
    switch lower(format_spec.field_format)
        case 'complex'
            % 실수부/허수부 형식
            if strcmp(coord_type, 'cylindrical')
                if isfield(cols, 'Er_re')
                    E1 = raw_data(:, cols.Er_re) + 1j * raw_data(:, cols.Er_im);
                else
                    E1 = zeros(n_points, 1);
                end
                E2 = raw_data(:, cols.Ephi_re) + 1j * raw_data(:, cols.Ephi_im);
                E3 = raw_data(:, cols.Ez_re) + 1j * raw_data(:, cols.Ez_im);
            else
                if isfield(cols, 'Er_re')
                    E1 = raw_data(:, cols.Er_re) + 1j * raw_data(:, cols.Er_im);
                else
                    E1 = zeros(n_points, 1);
                end
                E2 = raw_data(:, cols.Etheta_re) + 1j * raw_data(:, cols.Etheta_im);
                E3 = raw_data(:, cols.Ephi_re) + 1j * raw_data(:, cols.Ephi_im);
            end
            
        case 'mag_phase'
            % 크기/위상(도) 형식
            if strcmp(coord_type, 'cylindrical')
                if isfield(cols, 'Er_mag')
                    E1 = raw_data(:, cols.Er_mag) .* exp(1j * raw_data(:, cols.Er_phase) * pi / 180);
                else
                    E1 = zeros(n_points, 1);
                end
                E2 = raw_data(:, cols.Ephi_mag) .* exp(1j * raw_data(:, cols.Ephi_phase) * pi / 180);
                E3 = raw_data(:, cols.Ez_mag) .* exp(1j * raw_data(:, cols.Ez_phase) * pi / 180);
            else
                if isfield(cols, 'Er_mag')
                    E1 = raw_data(:, cols.Er_mag) .* exp(1j * raw_data(:, cols.Er_phase) * pi / 180);
                else
                    E1 = zeros(n_points, 1);
                end
                E2 = raw_data(:, cols.Etheta_mag) .* exp(1j * raw_data(:, cols.Etheta_phase) * pi / 180);
                E3 = raw_data(:, cols.Ephi_mag) .* exp(1j * raw_data(:, cols.Ephi_phase) * pi / 180);
            end
            
        case 'db_phase'
            % dB/위상(도) 형식
            if strcmp(coord_type, 'cylindrical')
                if isfield(cols, 'Er_dB')
                    E1 = 10.^(raw_data(:, cols.Er_dB) / 20) .* exp(1j * raw_data(:, cols.Er_phase) * pi / 180);
                else
                    E1 = zeros(n_points, 1);
                end
                E2 = 10.^(raw_data(:, cols.Ephi_dB) / 20) .* exp(1j * raw_data(:, cols.Ephi_phase) * pi / 180);
                E3 = 10.^(raw_data(:, cols.Ez_dB) / 20) .* exp(1j * raw_data(:, cols.Ez_phase) * pi / 180);
            else
                if isfield(cols, 'Er_dB')
                    E1 = 10.^(raw_data(:, cols.Er_dB) / 20) .* exp(1j * raw_data(:, cols.Er_phase) * pi / 180);
                else
                    E1 = zeros(n_points, 1);
                end
                E2 = 10.^(raw_data(:, cols.Etheta_dB) / 20) .* exp(1j * raw_data(:, cols.Etheta_phase) * pi / 180);
                E3 = 10.^(raw_data(:, cols.Ephi_dB) / 20) .* exp(1j * raw_data(:, cols.Ephi_phase) * pi / 180);
            end
            
        otherwise
            error('유효하지 않은 필드 형식: %s', format_spec.field_format);
    end
end

%% 데이터 내보내기 함수들
function saveFFDataToCSV(filename, data_ff)
    % Far-Field 데이터를 CSV 형식으로 저장
    %
    % 입력:
    %   filename - 저장할 파일 경로
    %   data_ff  - Far-Field 데이터 구조체
    
    fprintf('Far-Field 데이터 CSV 저장: %s\n', filename);
    
    fid = fopen(filename, 'w');
    if fid == -1
        error('파일을 생성할 수 없습니다: %s', filename);
    end
    
    % 헤더 작성
    fprintf(fid, 'Theta(deg),Phi(deg),Etheta_Re,Etheta_Im,Ephi_Re,Ephi_Im,Etotal_dB,Directivity_dBi\n');
    
    % 전계 크기 계산
    Etheta = data_ff.E_theta;
    Ephi = data_ff.E_phi;
    E_total = sqrt(abs(Etheta).^2 + abs(Ephi).^2);
    E_total_dB = 20 * log10(E_total / max(E_total) + eps);
    
    % 지향성 계산 (간단한 근사)
    D = E_total.^2;
    D_max = max(D);
    D_dBi = 10 * log10(D / D_max + eps);
    
    % 데이터 작성
    for i = 1:length(data_ff.theta)
        fprintf(fid, '%.4f,%.4f,%.6e,%.6e,%.6e,%.6e,%.4f,%.4f\n', ...
                data_ff.theta(i) * 180 / pi, ...
                data_ff.phi(i) * 180 / pi, ...
                real(Etheta(i)), imag(Etheta(i)), ...
                real(Ephi(i)), imag(Ephi(i)), ...
                E_total_dB(i), D_dBi(i));
    end
    
    fclose(fid);
    fprintf('  저장 완료: %d 포인트\n', length(data_ff.theta));
end

function saveFFDataToFEKO(filename, data_ff)
    % Far-Field 데이터를 FEKO FFE 형식으로 저장
    %
    % 입력:
    %   filename - 저장할 파일 경로
    %   data_ff  - Far-Field 데이터 구조체
    
    fprintf('Far-Field 데이터 FEKO 형식 저장: %s\n', filename);
    
    fid = fopen(filename, 'w');
    if fid == -1
        error('파일을 생성할 수 없습니다: %s', filename);
    end
    
    % 헤더 작성
    fprintf(fid, '##File Type: Far field  \n');
    fprintf(fid, '##File Format: 7\n');
    fprintf(fid, '##Source: NF2FF Converter\n');
    fprintf(fid, '##Date: %s\n', datestr(now));
    fprintf(fid, '#Request Name: FarField\n');
    fprintf(fid, '#Frequency: %.6e\n', 0);  % 주파수 정보가 없는 경우
    fprintf(fid, '#Coordinate System: Spherical\n');
    fprintf(fid, '#No. of Theta Samples: %d\n', length(unique(data_ff.theta)));
    fprintf(fid, '#No. of Phi Samples: %d\n', length(unique(data_ff.phi)));
    fprintf(fid, '#                 "Theta"               "Phi"        "Re(Etheta)"        "Im(Etheta)"          "Re(Ephi)"          "Im(Ephi)"     "Directivity(Total)"\n');
    
    % 지향성 계산
    Etheta = data_ff.E_theta;
    Ephi = data_ff.E_phi;
    E_total = sqrt(abs(Etheta).^2 + abs(Ephi).^2);
    D = E_total.^2;
    D_max = max(D);
    D_dBi = 10 * log10(D / D_max * 4 * pi + eps);  % 근사 지향성
    
    % 데이터 작성
    for i = 1:length(data_ff.theta)
        fprintf(fid, '%20.10e %20.10e %20.10e %20.10e %20.10e %20.10e %20.10e\n', ...
                data_ff.theta(i) * 180 / pi, ...
                data_ff.phi(i) * 180 / pi, ...
                real(Etheta(i)), imag(Etheta(i)), ...
                real(Ephi(i)), imag(Ephi(i)), ...
                D_dBi(i));
    end
    
    fclose(fid);
    fprintf('  저장 완료: %d 포인트\n', length(data_ff.theta));
end

function saveFFDataToGRASP(filename, data_ff)
    % Far-Field 데이터를 GRASP cut 형식으로 저장
    %
    % 입력:
    %   filename - 저장할 파일 경로
    %   data_ff  - Far-Field 데이터 구조체
    
    fprintf('Far-Field 데이터 GRASP 형식 저장: %s\n', filename);
    
    fid = fopen(filename, 'w');
    if fid == -1
        error('파일을 생성할 수 없습니다: %s', filename);
    end
    
    % 고유 phi 값 찾기
    phi_unique = unique(data_ff.phi);
    
    for p = 1:length(phi_unique)
        phi_val = phi_unique(p);
        
        % 해당 phi에 대한 데이터 추출
        idx = abs(data_ff.phi - phi_val) < 1e-10;
        theta_cut = data_ff.theta(idx);
        Etheta_cut = data_ff.E_theta(idx);
        Ephi_cut = data_ff.E_phi(idx);
        
        % 정렬
        [theta_cut, sort_idx] = sort(theta_cut);
        Etheta_cut = Etheta_cut(sort_idx);
        Ephi_cut = Ephi_cut(sort_idx);
        
        % Cut 헤더
        fprintf(fid, 'Field data in cut format\n');
        fprintf(fid, ' %.6f %.6f %.6f\n', phi_val * 180 / pi, 0.0, 0.0);
        fprintf(fid, ' %d %d\n', 2, 3);  % ICOMP, ICUT
        fprintf(fid, ' %d\n', length(theta_cut));
        fprintf(fid, ' %.6f %.6f\n', theta_cut(1) * 180 / pi, theta_cut(end) * 180 / pi);
        
        % 데이터 작성
        for i = 1:length(theta_cut)
            fprintf(fid, '%15.8e %15.8e %15.8e %15.8e\n', ...
                    real(Etheta_cut(i)), imag(Etheta_cut(i)), ...
                    real(Ephi_cut(i)), imag(Ephi_cut(i)));
        end
        
        fprintf(fid, '\n');
    end
    
    fclose(fid);
    fprintf('  저장 완료: %d cuts\n', length(phi_unique));
end

%% 추가 시각화 함수들
function plotPolarPattern(data_ff, phi_cut, normalize)
    % 극좌표 방사 패턴 플롯
    %
    % 입력:
    %   data_ff   - Far-Field 데이터 구조체
    %   phi_cut   - phi 컷 각도 (rad)
    %   normalize - 정규화 여부 (기본: true)
    
    if nargin < 3
        normalize = true;
    end
    
    % phi 컷에 해당하는 데이터 추출
    phi_unique = unique(data_ff.phi);
    [~, phi_idx] = min(abs(phi_unique - phi_cut));
    phi_selected = phi_unique(phi_idx);
    
    idx = abs(data_ff.phi - phi_selected) < 1e-10;
    theta_cut = data_ff.theta(idx);
    Etheta_cut = data_ff.E_theta(idx);
    Ephi_cut = data_ff.E_phi(idx);
    
    % 전계 크기 계산
    E_total = sqrt(abs(Etheta_cut).^2 + abs(Ephi_cut).^2);
    
    if normalize
        E_total = E_total / max(E_total);
        E_total_dB = 20 * log10(E_total + eps);
        E_total_dB = max(E_total_dB, -40);  % -40 dB 하한
        r_plot = E_total_dB + 40;  % 양수로 변환
        r_label = 'Normalized Pattern (dB)';
    else
        r_plot = E_total;
        r_label = 'E-Field Magnitude';
    end
    
    % 정렬
    [theta_cut, sort_idx] = sort(theta_cut);
    r_plot = r_plot(sort_idx);
    
    % 극좌표 플롯
    figure;
    
    % Octave 호환 극좌표 플롯
    if exist('polar', 'file')
        polar(theta_cut, r_plot, 'b-', 'LineWidth', 2);
    else
        % polar 함수가 없는 경우 수동 구현
        x = r_plot .* cos(theta_cut);
        y = r_plot .* sin(theta_cut);
        plot(x, y, 'b-', 'LineWidth', 2);
        axis equal;
        grid on;
        
        % 원형 그리드 추가
        hold on;
        if normalize
            r_grid = [10, 20, 30, 40];
            for rg = r_grid
                th = linspace(0, 2*pi, 100);
                plot(rg * cos(th), rg * sin(th), 'k:', 'LineWidth', 0.5);
            end
        end
        hold off;
    end
    
    title(sprintf('Polar Pattern (Phi = %.1f°)', phi_selected * 180 / pi));
    
    fprintf('극좌표 패턴 플롯 생성 완료 (Phi = %.1f°)\n', phi_selected * 180 / pi);
end

function plotComparisonPattern(data_ff1, data_ff2, phi_cut, labels)
    % 두 방사 패턴 비교 플롯
    %
    % 입력:
    %   data_ff1 - 첫 번째 Far-Field 데이터
    %   data_ff2 - 두 번째 Far-Field 데이터
    %   phi_cut  - phi 컷 각도 (rad)
    %   labels   - 범례 레이블 (셀 배열)
    
    if nargin < 4
        labels = {'Data 1', 'Data 2'};
    end
    
    figure;
    
    % 첫 번째 데이터
    phi_unique1 = unique(data_ff1.phi);
    [~, phi_idx1] = min(abs(phi_unique1 - phi_cut));
    phi_selected1 = phi_unique1(phi_idx1);
    
    idx1 = abs(data_ff1.phi - phi_selected1) < 1e-10;
    theta1 = data_ff1.theta(idx1);
    E_total1 = sqrt(abs(data_ff1.E_theta(idx1)).^2 + abs(data_ff1.E_phi(idx1)).^2);
    E_total1_dB = 20 * log10(E_total1 / max(E_total1) + eps);
    
    [theta1, sort_idx1] = sort(theta1);
    E_total1_dB = E_total1_dB(sort_idx1);
    
    % 두 번째 데이터
    phi_unique2 = unique(data_ff2.phi);
    [~, phi_idx2] = min(abs(phi_unique2 - phi_cut));
    phi_selected2 = phi_unique2(phi_idx2);
    
    idx2 = abs(data_ff2.phi - phi_selected2) < 1e-10;
    theta2 = data_ff2.theta(idx2);
    E_total2 = sqrt(abs(data_ff2.E_theta(idx2)).^2 + abs(data_ff2.E_phi(idx2)).^2);
    E_total2_dB = 20 * log10(E_total2 / max(E_total2) + eps);
    
    [theta2, sort_idx2] = sort(theta2);
    E_total2_dB = E_total2_dB(sort_idx2);
    
    % 플롯
    plot(theta1 * 180 / pi, E_total1_dB, 'b-', 'LineWidth', 2);
    hold on;
    plot(theta2 * 180 / pi, E_total2_dB, 'r--', 'LineWidth', 2);
    hold off;
    
    xlabel('Theta (degrees)');
    ylabel('Normalized Pattern (dB)');
    title(sprintf('Pattern Comparison (Phi = %.1f°)', phi_cut * 180 / pi));
    legend(labels, 'Location', 'best');
    grid on;
    ylim([-40, 0]);
    
    fprintf('비교 패턴 플롯 생성 완료\n');
end

function plotPhasePlot(data_ff, phi_cut)
    % 위상 패턴 플롯
    %
    % 입력:
    %   data_ff - Far-Field 데이터 구조체
    %   phi_cut - phi 컷 각도 (rad)
    
    % phi 컷에 해당하는 데이터 추출
    phi_unique = unique(data_ff.phi);
    [~, phi_idx] = min(abs(phi_unique - phi_cut));
    phi_selected = phi_unique(phi_idx);
    
    idx = abs(data_ff.phi - phi_selected) < 1e-10;
    theta_cut = data_ff.theta(idx);
    Etheta_cut = data_ff.E_theta(idx);
    Ephi_cut = data_ff.E_phi(idx);
    
    % 위상 계산
    phase_theta = angle(Etheta_cut) * 180 / pi;
    phase_phi = angle(Ephi_cut) * 180 / pi;
    
    % 정렬
    [theta_cut, sort_idx] = sort(theta_cut);
    phase_theta = phase_theta(sort_idx);
    phase_phi = phase_phi(sort_idx);
    
    % 위상 언래핑
    phase_theta = unwrap(phase_theta * pi / 180) * 180 / pi;
    phase_phi = unwrap(phase_phi * pi / 180) * 180 / pi;
    
    % 플롯
    figure;
    subplot(2, 1, 1);
    plot(theta_cut * 180 / pi, phase_theta, 'b-', 'LineWidth', 1.5);
    xlabel('Theta (degrees)');
    ylabel('Phase (degrees)');
    title(sprintf('E_\\theta Phase (Phi = %.1f°)', phi_selected * 180 / pi));
    grid on;
    
    subplot(2, 1, 2);
    plot(theta_cut * 180 / pi, phase_phi, 'r-', 'LineWidth', 1.5);
    xlabel('Theta (degrees)');
    ylabel('Phase (degrees)');
    title(sprintf('E_\\phi Phase (Phi = %.1f°)', phi_selected * 180 / pi));
    grid on;
    
    fprintf('위상 패턴 플롯 생성 완료 (Phi = %.1f°)\n', phi_selected * 180 / pi);
end

function plotAxialRatio(data_ff, phi_cut)
    % 축비(Axial Ratio) 플롯
    %
    % 입력:
    %   data_ff - Far-Field 데이터 구조체
    %   phi_cut - phi 컷 각도 (rad)
    
    % phi 컷에 해당하는 데이터 추출
    phi_unique = unique(data_ff.phi);
    [~, phi_idx] = min(abs(phi_unique - phi_cut));
    phi_selected = phi_unique(phi_idx);
    
    idx = abs(data_ff.phi - phi_selected) < 1e-10;
    theta_cut = data_ff.theta(idx);
    Etheta_cut = data_ff.E_theta(idx);
    Ephi_cut = data_ff.E_phi(idx);
    
    % 축비 계산
    % AR = (|Etheta|^2 + |Ephi|^2 + |Etheta^2 + Ephi^2|) / 
    %      (|Etheta|^2 + |Ephi|^2 - |Etheta^2 + Ephi^2|)
    
    E_sum_sq = Etheta_cut.^2 + Ephi_cut.^2;
    E_mag_sq_sum = abs(Etheta_cut).^2 + abs(Ephi_cut).^2;
    
    numerator = E_mag_sq_sum + abs(E_sum_sq);
    denominator = E_mag_sq_sum - abs(E_sum_sq);
    
    AR = sqrt(abs(numerator ./ (denominator + eps)));
    AR_dB = 20 * log10(AR);
    
    % 정렬
    [theta_cut, sort_idx] = sort(theta_cut);
    AR_dB = AR_dB(sort_idx);
    
    % 플롯
    figure;
    plot(theta_cut * 180 / pi, AR_dB, 'b-', 'LineWidth', 1.5);
    xlabel('Theta (degrees)');
    ylabel('Axial Ratio (dB)');
    title(sprintf('Axial Ratio (Phi = %.1f°)', phi_selected * 180 / pi));
    grid on;
    ylim([0, min(40, max(AR_dB) + 5)]);
    
    % 3 dB 기준선
    hold on;
    plot(theta_cut([1, end]) * 180 / pi, [3, 3], 'r--', 'LineWidth', 1);
    legend('Axial Ratio', '3 dB Threshold', 'Location', 'best');
    hold off;
    
    fprintf('축비 플롯 생성 완료 (Phi = %.1f°)\n', phi_selected * 180 / pi);
end

function plotCoPolarCrossPolar(data_ff, phi_cut, pol_type)
    % Co-polar/Cross-polar 패턴 플롯
    %
    % 입력:
    %   data_ff  - Far-Field 데이터 구조체
    %   phi_cut  - phi 컷 각도 (rad)
    %   pol_type - 편파 유형: 'linear_v', 'linear_h', 'rhcp', 'lhcp'
    
    if nargin < 3
        pol_type = 'linear_v';
    end
    
    % phi 컷에 해당하는 데이터 추출
    phi_unique = unique(data_ff.phi);
    [~, phi_idx] = min(abs(phi_unique - phi_cut));
    phi_selected = phi_unique(phi_idx);
    
    idx = abs(data_ff.phi - phi_selected) < 1e-10;
    theta_cut = data_ff.theta(idx);
    Etheta_cut = data_ff.E_theta(idx);
    Ephi_cut = data_ff.E_phi(idx);
    
    % Co-pol/Cross-pol 계산
    switch lower(pol_type)
        case 'linear_v'
            % 수직 편파: Co-pol = Etheta, Cross-pol = Ephi
            E_copol = Etheta_cut;
            E_xpol = Ephi_cut;
            pol_label = 'Vertical Polarization';
            
        case 'linear_h'
            % 수평 편파: Co-pol = Ephi, Cross-pol = Etheta
            E_copol = Ephi_cut;
            E_xpol = Etheta_cut;
            pol_label = 'Horizontal Polarization';
            
        case 'rhcp'
            % 우선원 편파
            E_copol = (Etheta_cut - 1j * Ephi_cut) / sqrt(2);
            E_xpol = (Etheta_cut + 1j * Ephi_cut) / sqrt(2);
            pol_label = 'RHCP';
            
        case 'lhcp'
            % 좌선원 편파
            E_copol = (Etheta_cut + 1j * Ephi_cut) / sqrt(2);
            E_xpol = (Etheta_cut - 1j * Ephi_cut) / sqrt(2);
            pol_label = 'LHCP';
            
        otherwise
            error('유효하지 않은 편파 유형: %s', pol_type);
    end
    
    % dB 변환
    E_copol_dB = 20 * log10(abs(E_copol) / max(abs(E_copol)) + eps);
    E_xpol_dB = 20 * log10(abs(E_xpol) / max(abs(E_copol)) + eps);
    
    % 정렬
    [theta_cut, sort_idx] = sort(theta_cut);
    E_copol_dB = E_copol_dB(sort_idx);
    E_xpol_dB = E_xpol_dB(sort_idx);
    
    % 플롯
    figure;
    plot(theta_cut * 180 / pi, E_copol_dB, 'b-', 'LineWidth', 2);
    hold on;
    plot(theta_cut * 180 / pi, E_xpol_dB, 'r--', 'LineWidth', 2);
    hold off;
    
    xlabel('Theta (degrees)');
    ylabel('Normalized Pattern (dB)');
    title(sprintf('Co-pol/Cross-pol Pattern - %s (Phi = %.1f°)', pol_label, phi_selected * 180 / pi));
    legend('Co-pol', 'Cross-pol', 'Location', 'best');
    grid on;
    ylim([-50, 0]);
    
    % 크로스폴 레벨 계산 (메인 빔 영역)
    main_beam_idx = abs(theta_cut) < 30 * pi / 180;
    if any(main_beam_idx)
        xpol_level = max(E_xpol_dB(main_beam_idx));
        fprintf('Cross-pol Level (main beam): %.2f dB\n', xpol_level);
    end
    
    fprintf('Co-pol/Cross-pol 플롯 생성 완료 (Phi = %.1f°)\n', phi_selected * 180 / pi);
end

%% 통계 분석 함수
function stats = analyzePatternStatistics(data_ff)
    % 방사 패턴 통계 분석
    %
    % 입력:
    %   data_ff - Far-Field 데이터 구조체
    %
    % 출력:
    %   stats   - 통계 정보 구조체
    
    fprintf('========================================\n');
    fprintf('방사 패턴 통계 분석\n');
    fprintf('========================================\n');
    
    Etheta = data_ff.E_theta;
    Ephi = data_ff.E_phi;
    E_total = sqrt(abs(Etheta).^2 + abs(Ephi).^2);
    
    % 기본 통계
    stats.E_max = max(E_total);
    stats.E_min = min(E_total);
    stats.E_mean = mean(E_total);
    stats.E_std = std(E_total);
    
    fprintf('전계 크기 통계:\n');
    fprintf('  최대값: %.4e\n', stats.E_max);
    fprintf('  최소값: %.4e\n', stats.E_min);
    fprintf('  평균: %.4e\n', stats.E_mean);
    fprintf('  표준편차: %.4e\n', stats.E_std);
    
    % 최대값 방향
    [~, max_idx] = max(E_total);
    stats.theta_max = data_ff.theta(max_idx);
    stats.phi_max = data_ff.phi(max_idx);
    
    fprintf('\n최대 방사 방향:\n');
    fprintf('  Theta: %.2f°\n', stats.theta_max * 180 / pi);
    fprintf('  Phi: %.2f°\n', stats.phi_max * 180 / pi);
    
    % 3 dB 빔폭 (주요 컷에서)
    phi_cuts = [0, pi/2];
    for i = 1:length(phi_cuts)
        phi_cut = phi_cuts(i);
        [hpbw, ~] = calculateBeamwidth(data_ff, phi_cut);
        fprintf('\n빔폭 (Phi = %.0f°):\n', phi_cut * 180 / pi);
        fprintf('  HPBW: %.2f°\n', hpbw * 180 / pi);
    end
    
    % 지향성
    D = calculateDirectivity(data_ff);
    stats.directivity_dBi = D;
    
    % 전방후방비 (Front-to-Back Ratio)
    idx_front = abs(data_ff.theta) < pi/2;
    idx_back = abs(data_ff.theta - pi) < pi/2 | data_ff.theta > pi/2;
    
    E_front_max = max(E_total(idx_front));
    E_back_max = max(E_total(idx_back));
    
    stats.FBR_dB = 20 * log10(E_front_max / (E_back_max + eps));
    
    fprintf('\n전방후방비 (F/B Ratio): %.2f dB\n', stats.FBR_dB);
    
    % 빔 효율 (근사)
    E_total_sq = E_total.^2;
    
    % 반전력 빔폭 내 전력 비율
    E_max_sq = max(E_total_sq);
    half_power_idx = E_total_sq >= 0.5 * E_max_sq;
    
    if sum(half_power_idx) > 0
        stats.beam_efficiency = sum(E_total_sq(half_power_idx)) / sum(E_total_sq);
    else
        stats.beam_efficiency = NaN;
    end
    
    fprintf('빔 효율 (근사): %.2f%%\n', stats.beam_efficiency * 100);
    
    fprintf('========================================\n');
end

function [error_rms, error_max, error_data] = comparePatterns(data_ff1, data_ff2)
    % 두 방사 패턴 비교 및 오차 계산
    %
    % 입력:
    %   data_ff1 - 첫 번째 Far-Field 데이터 (기준)
    %   data_ff2 - 두 번째 Far-Field 데이터 (비교)
    %
    % 출력:
    %   error_rms  - RMS 오차 (dB)
    %   error_max  - 최대 오차 (dB)
    %   error_data - 오차 데이터 구조체
    
    fprintf('========================================\n');
    fprintf('방사 패턴 비교\n');
    fprintf('========================================\n');
    
    % 좌표 일치 확인
    if length(data_ff1.theta) ~= length(data_ff2.theta)
        warning('데이터 포인트 수가 다릅니다. 보간을 수행합니다.');
        data_ff2 = interpolateFFData(data_ff2, data_ff1.theta, data_ff1.phi);
    end
    
    % 전계 크기 계산
    E1 = sqrt(abs(data_ff1.E_theta).^2 + abs(data_ff1.E_phi).^2);
    E2 = sqrt(abs(data_ff2.E_theta).^2 + abs(data_ff2.E_phi).^2);
    
    % 정규화
    E1_norm = E1 / max(E1);
    E2_norm = E2 / max(E2);
    
    % dB 변환
    E1_dB = 20 * log10(E1_norm + eps);
    E2_dB = 20 * log10(E2_norm + eps);
    
    % 오차 계산
    error_dB = E1_dB - E2_dB;
    
    % 유효 범위 (메인 로브 및 주요 사이드로브)
    valid_idx = E1_dB > -30;  % -30 dB 이상인 영역만 고려
    
    if sum(valid_idx) > 0
        error_rms = sqrt(mean(error_dB(valid_idx).^2));
        error_max = max(abs(error_dB(valid_idx)));
    else
        error_rms = sqrt(mean(error_dB.^2));
        error_max = max(abs(error_dB));
    end
    
    % 오차 데이터 구조체
    error_data.theta = data_ff1.theta;
    error_data.phi = data_ff1.phi;
    error_data.error_dB = error_dB;
    error_data.E1_dB = E1_dB;
    error_data.E2_dB = E2_dB;
    
    fprintf('오차 분석 결과:\n');
    fprintf('  RMS 오차: %.2f dB\n', error_rms);
    fprintf('  최대 오차: %.2f dB\n', error_max);
    fprintf('  분석 포인트 수: %d (총 %d 중 유효)\n', sum(valid_idx), length(valid_idx));
    
    % 상관 계수
    corr_coef = corrcoef(E1_norm(valid_idx), E2_norm(valid_idx));
    fprintf('  상관 계수: %.4f\n', corr_coef(1, 2));
    
    fprintf('========================================\n');
end

function data_ff_interp = interpolateFFData(data_ff, theta_new, phi_new)
    % Far-Field 데이터 보간
    %
    % 입력:
    %   data_ff   - 원본 Far-Field 데이터
    %   theta_new - 새로운 theta 좌표
    %   phi_new   - 새로운 phi 좌표
    %
    % 출력:
    %   data_ff_interp - 보간된 Far-Field 데이터
    
    % 원본 데이터를 격자 형태로 변환
    theta_unique = unique(data_ff.theta);
    phi_unique = unique(data_ff.phi);
    
    n_theta = length(theta_unique);
    n_phi = length(phi_unique);
    
    % 2D 격자 생성
    E_theta_grid = reshape(data_ff.E_theta, n_phi, n_theta);
    E_phi_grid = reshape(data_ff.E_phi, n_phi, n_theta);
    
    % 보간 (Octave 호환)
    [THETA_old, PHI_old] = meshgrid(theta_unique, phi_unique);
    
    theta_new_unique = unique(theta_new);
    phi_new_unique = unique(phi_new);
    [THETA_new, PHI_new] = meshgrid(theta_new_unique, phi_new_unique);
    
    % 실수부/허수부 분리 보간
    E_theta_re_interp = interp2(THETA_old, PHI_old, real(E_theta_grid), THETA_new, PHI_new, 'linear', 0);
    E_theta_im_interp = interp2(THETA_old, PHI_old, imag(E_theta_grid), THETA_new, PHI_new, 'linear', 0);
    E_phi_re_interp = interp2(THETA_old, PHI_old, real(E_phi_grid), THETA_new, PHI_new, 'linear', 0);
    E_phi_im_interp = interp2(THETA_old, PHI_old, imag(E_phi_grid), THETA_new, PHI_new, 'linear', 0);
    
    % 결과 구조체 생성
    data_ff_interp.theta = theta_new;
    data_ff_interp.phi = phi_new;
    data_ff_interp.E_theta = E_theta_re_interp(:) + 1j * E_theta_im_interp(:);
    data_ff_interp.E_phi = E_phi_re_interp(:) + 1j * E_phi_im_interp(:);
end

%% 프로브 보정 함수
function data_nf_corrected = applyProbeCorrection(data_nf, probe_pattern, coord_type)
    % 프로브 패턴 보정 적용
    %
    % 입력:
    %   data_nf       - Near-Field 측정 데이터
    %   probe_pattern - 프로브 방사 패턴 구조체
    %   coord_type    - 좌표계: 'cylindrical' 또는 'spherical'
    %
    % 출력:
    %   data_nf_corrected - 프로브 보정된 Near-Field 데이터
    
    fprintf('프로브 패턴 보정 적용 중...\n');
    
    if nargin < 3
        coord_type = 'cylindrical';
    end
    
    % 원본 데이터 복사
    data_nf_corrected = data_nf;
    
    n_points = size(data_nf.E, 1);
    
    switch lower(coord_type)
        case 'cylindrical'
            % 원통형 스캔의 프로브 보정
            % 각 측정점에서의 프로브 방향 계산
            
            for i = 1:n_points
                % 측정점의 좌표
                phi_m = data_nf.phi(i);
                z_m = data_nf.z(i);
                r_m = data_nf.r(i);
                
                % 프로브에서 본 AUT 방향 (theta_p, phi_p)
                % 원통 스캔에서 프로브는 일반적으로 반경방향을 향함
                theta_p = atan2(sqrt(r_m^2), z_m);
                phi_p = phi_m + pi;  % 반대 방향
                
                % 프로브 패턴에서 보정 계수 획득
                [P_theta, P_phi] = getProbePatternValue(probe_pattern, theta_p, phi_p);
                
                % 보정 적용 (나눗셈)
                if abs(P_theta) > 1e-10
                    data_nf_corrected.E(i, 2) = data_nf.E(i, 2) / P_theta;
                end
                if abs(P_phi) > 1e-10
                    data_nf_corrected.E(i, 3) = data_nf.E(i, 3) / P_phi;
                end
            end
            
        case 'spherical'
            % 구형 스캔의 프로브 보정
            
            for i = 1:n_points
                theta_m = data_nf.theta(i);
                phi_m = data_nf.phi(i);
                
                % 프로브에서 본 AUT 방향
                % 구형 스캔에서 프로브는 원점을 향함
                theta_p = pi - theta_m;
                phi_p = phi_m + pi;
                if phi_p > 2*pi
                    phi_p = phi_p - 2*pi;
                end
                
                % 프로브 패턴에서 보정 계수 획득
                [P_theta, P_phi] = getProbePatternValue(probe_pattern, theta_p, phi_p);
                
                % 보정 적용
                if abs(P_theta) > 1e-10
                    data_nf_corrected.E(i, 2) = data_nf.E(i, 2) / P_theta;
                end
                if abs(P_phi) > 1e-10
                    data_nf_corrected.E(i, 3) = data_nf.E(i, 3) / P_phi;
                end
            end
            
        otherwise
            error('유효하지 않은 좌표계: %s', coord_type);
    end
    
    fprintf('프로브 보정 완료: %d 포인트 처리됨\n', n_points);
end

function [P_theta, P_phi] = getProbePatternValue(probe_pattern, theta, phi)
    % 프로브 패턴에서 특정 방향의 값 보간
    %
    % 입력:
    %   probe_pattern - 프로브 패턴 구조체
    %   theta, phi    - 조회할 방향 (rad)
    %
    % 출력:
    %   P_theta, P_phi - 해당 방향의 프로브 패턴 값
    
    % 각도 범위 조정
    theta = mod(theta, pi);
    phi = mod(phi, 2*pi);
    
    % 프로브 패턴 좌표
    theta_probe = probe_pattern.theta;
    phi_probe = probe_pattern.phi;
    
    % 가장 가까운 점 찾기 (단순 최근접 이웃)
    [THETA_p, PHI_p] = meshgrid(unique(theta_probe), unique(phi_probe));
    
    % 2D 보간
    if isfield(probe_pattern, 'E_theta')
        E_theta_grid = reshape(probe_pattern.E_theta, size(PHI_p));
        E_phi_grid = reshape(probe_pattern.E_phi, size(PHI_p));
        
        P_theta = interp2(unique(theta_probe), unique(phi_probe), ...
                          abs(E_theta_grid), theta, phi, 'linear', 1);
        P_phi = interp2(unique(theta_probe), unique(phi_probe), ...
                        abs(E_phi_grid), theta, phi, 'linear', 1);
    else
        % 프로브 패턴이 단순 함수로 정의된 경우
        P_theta = 1;
        P_phi = 1;
    end
    
    % 정규화
    if P_theta < 1e-10
        P_theta = 1e-10;
    end
    if P_phi < 1e-10
        P_phi = 1e-10;
    end
end

function probe_pattern = createIdealProbePattern(probe_type, frequency)
    % 이상적인 프로브 패턴 생성
    %
    % 입력:
    %   probe_type - 프로브 유형: 'dipole', 'owg', 'horn'
    %   frequency  - 주파수 (Hz)
    %
    % 출력:
    %   probe_pattern - 프로브 패턴 구조체
    
    fprintf('이상적인 %s 프로브 패턴 생성 중...\n', probe_type);
    
    % 좌표 생성
    theta_vec = linspace(0, pi, 91);
    phi_vec = linspace(0, 2*pi, 73);
    [THETA, PHI] = meshgrid(theta_vec, phi_vec);
    
    switch lower(probe_type)
        case 'dipole'
            % 이상적인 다이폴 안테나 패턴
            % E_theta = sin(theta), E_phi = 0
            E_theta = sin(THETA);
            E_phi = zeros(size(THETA));
            
        case 'owg'
            % Open-Ended Waveguide 패턴 (근사)
            % 코사인 테이퍼 패턴
            c = 3e8;
            lambda = c / frequency;
            
            % WR-90 도파관 크기 가정 (X-band)
            a = 22.86e-3;  % 넓은 쪽
            b = 10.16e-3;  % 좁은 쪽
            
            k = 2 * pi / lambda;
            
            % E-plane (phi = 0, 180)
            % H-plane (phi = 90, 270)
            
            u = k * a/2 * sin(THETA) .* cos(PHI);
            v = k * b/2 * sin(THETA) .* sin(PHI);
            
            % sinc 함수
            sinc_u = ones(size(u));
            sinc_u(u ~= 0) = sin(u(u ~= 0)) ./ u(u ~= 0);
            
            sinc_v = ones(size(v));
            sinc_v(v ~= 0) = sin(v(v ~= 0)) ./ v(v ~= 0);
            
            E_theta = cos(PHI) .* sinc_u .* sinc_v;
            E_phi = -cos(THETA) .* sin(PHI) .* sinc_u .* sinc_v;
            
        case 'horn'
            % 피라미드 혼 안테나 패턴 (근사)
            c = 3e8;
            lambda = c / frequency;
            
            % 표준 게인 혼 크기 가정
            A = 3 * lambda;  % 개구면 가로
            B = 2.5 * lambda;  % 개구면 세로
            
            k = 2 * pi / lambda;
            
            u = k * A/2 * sin(THETA) .* cos(PHI);
            v = k * B/2 * sin(THETA) .* sin(PHI);
            
            % 개구면 분포 (코사인 테이퍼)
            sinc_u = ones(size(u));
            sinc_u(u ~= 0) = sin(u(u ~= 0)) ./ u(u ~= 0);
            
            % H-plane은 cos^2 테이퍼
            cos_factor = cos(pi/2 * u / (k * A/2));
            cos_factor(abs(u) > k * A/2) = 0;
            
            sinc_v = ones(size(v));
            sinc_v(v ~= 0) = sin(v(v ~= 0)) ./ v(v ~= 0);
            
            E_theta = cos(PHI) .* cos_factor .* sinc_v .* (1 + cos(THETA)) / 2;
            E_phi = -sin(PHI) .* sinc_u .* sinc_v .* (1 + cos(THETA)) / 2;
            
        otherwise
            % 등방성 프로브 (보정 없음과 동일)
            E_theta = ones(size(THETA));
            E_phi = ones(size(THETA));
            warning('알 수 없는 프로브 유형. 등방성 패턴 사용.');
    end
    
    % 구조체 생성
    probe_pattern.theta = THETA(:);
    probe_pattern.phi = PHI(:);
    probe_pattern.E_theta = E_theta(:);
    probe_pattern.E_phi = E_phi(:);
    probe_pattern.type = probe_type;
    probe_pattern.frequency = frequency;
    
    fprintf('프로브 패턴 생성 완료: %d 포인트\n', length(probe_pattern.theta));
end

%% AUT 회전 및 정렬 함수
function data_ff_aligned = alignPattern(data_ff, theta_offset, phi_offset)
    % 방사 패턴 정렬 (좌표 오프셋 보정)
    %
    % 입력:
    %   data_ff      - Far-Field 데이터
    %   theta_offset - theta 오프셋 (rad)
    %   phi_offset   - phi 오프셋 (rad)
    %
    % 출력:
    %   data_ff_aligned - 정렬된 Far-Field 데이터
    
    fprintf('패턴 정렬 중 (Theta offset: %.2f°, Phi offset: %.2f°)...\n', ...
            theta_offset * 180 / pi, phi_offset * 180 / pi);
    
    % 데이터 복사
    data_ff_aligned = data_ff;
    
    % 좌표 오프셋 적용
    theta_new = data_ff.theta - theta_offset;
    phi_new = data_ff.phi - phi_offset;
    
    % 각도 범위 조정
    % theta: [0, pi]
    theta_new = abs(theta_new);
    theta_new(theta_new > pi) = 2*pi - theta_new(theta_new > pi);
    
    % phi: [0, 2*pi]
    phi_new = mod(phi_new, 2*pi);
    
    data_ff_aligned.theta = theta_new;
    data_ff_aligned.phi = phi_new;
    
    fprintf('패턴 정렬 완료\n');
end

function [theta_offset, phi_offset] = findPatternPeak(data_ff)
    % 방사 패턴 최대값 방향 찾기
    %
    % 입력:
    %   data_ff - Far-Field 데이터
    %
    % 출력:
    %   theta_offset - 최대값 theta 위치 (rad)
    %   phi_offset   - 최대값 phi 위치 (rad)
    
    E_total = sqrt(abs(data_ff.E_theta).^2 + abs(data_ff.E_phi).^2);
    
    [~, max_idx] = max(E_total);
    
    theta_offset = data_ff.theta(max_idx);
    phi_offset = data_ff.phi(max_idx);
    
    fprintf('패턴 최대값 위치: Theta = %.2f°, Phi = %.2f°\n', ...
            theta_offset * 180 / pi, phi_offset * 180 / pi);
end

function data_ff_rotated = rotatePattern(data_ff, rot_axis, rot_angle)
    % 방사 패턴 3D 회전
    %
    % 입력:
    %   data_ff   - Far-Field 데이터
    %   rot_axis  - 회전축: 'x', 'y', 'z' 또는 [ax, ay, az] 벡터
    %   rot_angle - 회전 각도 (rad)
    %
    % 출력:
    %   data_ff_rotated - 회전된 Far-Field 데이터
    
    fprintf('패턴 회전 중 (축: %s, 각도: %.2f°)...\n', ...
            mat2str(rot_axis), rot_angle * 180 / pi);
    
    % 회전 행렬 생성
    if ischar(rot_axis)
        switch lower(rot_axis)
            case 'x'
                rot_axis = [1, 0, 0];
            case 'y'
                rot_axis = [0, 1, 0];
            case 'z'
                rot_axis = [0, 0, 1];
            otherwise
                error('유효하지 않은 회전축');
        end
    end
    
    % 축 정규화
    rot_axis = rot_axis / norm(rot_axis);
    
    % Rodrigues' rotation formula를 이용한 회전 행렬
    K = [0, -rot_axis(3), rot_axis(2);
         rot_axis(3), 0, -rot_axis(1);
         -rot_axis(2), rot_axis(1), 0];
    
    R = eye(3) + sin(rot_angle) * K + (1 - cos(rot_angle)) * K^2;
    
    % 구면 좌표를 직교 좌표로 변환
    n_points = length(data_ff.theta);
    
    x = sin(data_ff.theta) .* cos(data_ff.phi);
    y = sin(data_ff.theta) .* sin(data_ff.phi);
    z = cos(data_ff.theta);
    
    % 좌표 회전
    xyz_old = [x(:), y(:), z(:)]';
    xyz_new = R * xyz_old;
    
    x_new = xyz_new(1, :)';
    y_new = xyz_new(2, :)';
    z_new = xyz_new(3, :)';
    
    % 직교 좌표를 구면 좌표로 변환
    r_new = sqrt(x_new.^2 + y_new.^2 + z_new.^2);
    theta_new = acos(z_new ./ (r_new + eps));
    phi_new = atan2(y_new, x_new);
    phi_new(phi_new < 0) = phi_new(phi_new < 0) + 2*pi;
    
    % 전계 벡터 회전
    % 구면 좌표계의 단위 벡터도 회전해야 함
    
    E_theta_new = zeros(n_points, 1);
    E_phi_new = zeros(n_points, 1);
    
    for i = 1:n_points
        % 원래 좌표계의 단위 벡터
        theta_old = data_ff.theta(i);
        phi_old = data_ff.phi(i);
        
        % theta 단위 벡터 (구면 좌표)
        e_theta_old = [cos(theta_old) * cos(phi_old);
                       cos(theta_old) * sin(phi_old);
                       -sin(theta_old)];
        
        % phi 단위 벡터 (구면 좌표)
        e_phi_old = [-sin(phi_old);
                     cos(phi_old);
                     0];
        
        % 단위 벡터 회전
        e_theta_rot = R * e_theta_old;
        e_phi_rot = R * e_phi_old;
        
        % 새 좌표계의 단위 벡터
        theta_n = theta_new(i);
        phi_n = phi_new(i);
        
        e_theta_new = [cos(theta_n) * cos(phi_n);
                       cos(theta_n) * sin(phi_n);
                       -sin(theta_n)];
        
        e_phi_new_vec = [-sin(phi_n);
                         cos(phi_n);
                         0];
        
        e_r_new = [sin(theta_n) * cos(phi_n);
                   sin(theta_n) * sin(phi_n);
                   cos(theta_n)];
        
        % 원래 전계 벡터
        E_vec_old = data_ff.E_theta(i) * e_theta_old + data_ff.E_phi(i) * e_phi_old;
        
        % 회전된 전계 벡터
        E_vec_rot = R * E_vec_old;
        
        % 새 좌표계 성분으로 분해
        E_theta_new(i) = dot(E_vec_rot, e_theta_new);
        E_phi_new(i) = dot(E_vec_rot, e_phi_new_vec);
    end
    
    % 결과 저장
    data_ff_rotated.theta = theta_new;
    data_ff_rotated.phi = phi_new;
    data_ff_rotated.E_theta = E_theta_new;
    data_ff_rotated.E_phi = E_phi_new;
    
    fprintf('패턴 회전 완료\n');
end

%% 윈도우 함수
function w = getWindowFunction(window_type, N, alpha)
    % 윈도우 함수 생성
    %
    % 입력:
    %   window_type - 윈도우 유형
    %   N           - 윈도우 길이
    %   alpha       - 윈도우 파라미터 (일부 윈도우에만 해당)
    %
    % 출력:
    %   w - 윈도우 벡터
    
    if nargin < 3
        alpha = 0.5;  % 기본값
    end
    
    n = (0:N-1)';
    
    switch lower(window_type)
        case 'rectangular'
            w = ones(N, 1);
            
        case 'hanning'
            w = 0.5 * (1 - cos(2 * pi * n / (N - 1)));
            
        case 'hamming'
            w = 0.54 - 0.46 * cos(2 * pi * n / (N - 1));
            
        case 'blackman'
            w = 0.42 - 0.5 * cos(2 * pi * n / (N - 1)) + 0.08 * cos(4 * pi * n / (N - 1));
            
        case 'kaiser'
            % Kaiser 윈도우 (베셀 함수 필요)
            beta = alpha;  % Kaiser 윈도우의 beta 파라미터
            
            % 베셀 함수 근사 (0차 제1종 수정 베셀 함수)
            m = n - (N-1)/2;
            arg = beta * sqrt(1 - (2*m/(N-1)).^2);
            
            I0_arg = besselApprox(arg);
            I0_beta = besselApprox(beta);
            
            w = I0_arg / I0_beta;
            
        case 'tukey'
            % Tukey (tapered cosine) 윈도우
            r = alpha;  % 테이퍼 비율
            
            w = ones(N, 1);
            
            n1 = floor(r * (N-1) / 2);
            n2 = ceil((N-1) * (1 - r/2));
            
            for i = 1:N
                if n(i) < n1
                    w(i) = 0.5 * (1 + cos(pi * (2*n(i)/(r*(N-1)) - 1)));
                elseif n(i) > n2
                    w(i) = 0.5 * (1 + cos(pi * (2*n(i)/(r*(N-1)) - 2/r + 1)));
                end
            end
            
        case 'gaussian'
            sigma = alpha * (N-1) / 2;
            w = exp(-0.5 * ((n - (N-1)/2) / sigma).^2);
            
        case 'cosine'
            % 코사인 윈도우 (raised cosine 가장자리)
            w = sin(pi * n / (N - 1));
            
        case 'cosine_squared'
            % 코사인 제곱 윈도우
            w = sin(pi * n / (N - 1)).^2;
            
        case 'taylor'
            % Taylor 윈도우 (사이드로브 레벨 제어)
            SLL = alpha;  % 사이드로브 레벨 (dB, 양수)
            nbar = 4;  % 근사 차수
            
            w = taylorWindow(N, SLL, nbar);
            
        otherwise
            warning('알 수 없는 윈도우 유형: %s. Rectangular 사용.', window_type);
            w = ones(N, 1);
    end
    
    % 정규화
    w = w / max(w);
end

function I0 = besselApprox(x)
    % 0차 제1종 수정 베셀 함수 근사
    %
    % 입력:
    %   x - 입력 값 (벡터 가능)
    %
    % 출력:
    %   I0 - 베셀 함수 값
    
    I0 = ones(size(x));
    
    for k = 1:25
        term = ((x/2).^k / factorial(k)).^2;
        I0 = I0 + term;
    end
end

function w = taylorWindow(N, SLL, nbar)
    % Taylor 윈도우 계산
    %
    % 입력:
    %   N    - 윈도우 길이
    %   SLL  - 사이드로브 레벨 (dB, 양수)
    %   nbar - 근사 차수
    %
    % 출력:
    %   w - Taylor 윈도우
    
    % A 파라미터 계산
    A = acosh(10^(SLL/20)) / pi;
    
    % sigma^2 계산
    sigma_sq = nbar^2 / (A^2 + (nbar - 0.5)^2);
    
    % F_m 계수 계산
    F = zeros(1, nbar);
    for m = 1:nbar
        num = 1;
        den = 1;
        for n_idx = 1:nbar
            if n_idx ~= m
                num = num * (1 - m^2 / (sigma_sq * (A^2 + (n_idx - 0.5)^2)));
                den = den * (1 - m^2 / n_idx^2);
            end
        end
        F(m) = (-1)^(m+1) * num / (2 * den);
    end
    
    % 윈도우 계산
    n = (0:N-1)' - (N-1)/2;
    w = ones(N, 1);
    
    for m = 1:nbar
        w = w + 2 * F(m) * cos(2 * pi * m * n / N);
    end
    
    w = w / max(w);
end

function w_2d = create2DWindow(window_type, N_phi, N_z, alpha)
    % 2D 윈도우 함수 생성 (원통형 스캔용)
    %
    % 입력:
    %   window_type - 윈도우 유형
    %   N_phi       - phi 방향 포인트 수
    %   N_z         - z 방향 포인트 수
    %   alpha       - 윈도우 파라미터
    %
    % 출력:
    %   w_2d - 2D 윈도우 행렬
    
    if nargin < 4
        alpha = 0.5;
    end
    
    % 1D 윈도우 생성
    w_phi = getWindowFunction(window_type, N_phi, alpha);
    w_z = getWindowFunction(window_type, N_z, alpha);
    
    % 2D 윈도우 (외적)
    w_2d = w_phi * w_z';
end

%% 유틸리티 함수
function printProgress(current, total, message)
    % 진행 상황 출력
    %
    % 입력:
    %   current - 현재 진행
    %   total   - 전체
    %   message - 메시지
    
    if nargin < 3
        message = 'Processing';
    end
    
    percent = current / total * 100;
    bar_length = 40;
    filled = round(bar_length * current / total);
    
    bar_str = [repmat('=', 1, filled), repmat(' ', 1, bar_length - filled)];
    
    fprintf('\r%s: [%s] %.1f%% (%d/%d)', message, bar_str, percent, current, total);
    
    if current == total
        fprintf('\n');
    end
end

function validateNFData(data_nf, coord_type)
    % Near-Field 데이터 유효성 검사
    %
    % 입력:
    %   data_nf    - Near-Field 데이터 구조체
    %   coord_type - 좌표계: 'cylindrical' 또는 'spherical'
    
    fprintf('Near-Field 데이터 유효성 검사 중...\n');
    
    errors = {};
    warnings = {};
    
    switch lower(coord_type)
        case 'cylindrical'
            % 필수 필드 확인
            if ~isfield(data_nf, 'phi')
                errors{end+1} = 'phi 필드가 없습니다.';
            end
            if ~isfield(data_nf, 'z')
                errors{end+1} = 'z 필드가 없습니다.';
            end
            if ~isfield(data_nf, 'E')
                errors{end+1} = 'E (전계) 필드가 없습니다.';
            end
            
            % 데이터 크기 일관성
            if isfield(data_nf, 'phi') && isfield(data_nf, 'z') && isfield(data_nf, 'E')
                n_phi = length(data_nf.phi);
                n_z = length(data_nf.z);
                n_E = size(data_nf.E, 1);
                
                if n_phi ~= n_E || n_z ~= n_E
                    warnings{end+1} = sprintf('데이터 크기 불일치: phi=%d, z=%d, E=%d', n_phi, n_z, n_E);
                end
            end
            
            % 각도 범위 확인
            if isfield(data_nf, 'phi')
                phi_range = max(data_nf.phi) - min(data_nf.phi);
                if phi_range < 1.9 * pi
                    warnings{end+1} = sprintf('phi 범위가 부족합니다: %.1f° (권장: 360°)', phi_range * 180 / pi);
                end
            end
            
        case 'spherical'
            % 필수 필드 확인
            if ~isfield(data_nf, 'theta')
                errors{end+1} = 'theta 필드가 없습니다.';
            end
            if ~isfield(data_nf, 'phi')
                errors{end+1} = 'phi 필드가 없습니다.';
            end
            if ~isfield(data_nf, 'E')
                errors{end+1} = 'E (전계) 필드가 없습니다.';
            end
            
            % 각도 범위 확인
            if isfield(data_nf, 'theta')
                theta_range = max(data_nf.theta) - min(data_nf.theta);
                if theta_range < 0.9 * pi
                    warnings{end+1} = sprintf('theta 범위가 부족합니다: %.1f° (권장: 180°)', theta_range * 180 / pi);
                end
            end
            
            if isfield(data_nf, 'phi')
                phi_range = max(data_nf.phi) - min(data_nf.phi);
                if phi_range < 1.9 * pi
                    warnings{end+1} = sprintf('phi 범위가 부족합니다: %.1f° (권장: 360°)', phi_range * 180 / pi);
                end
            end
    end
    
    % NaN/Inf 확인
    if isfield(data_nf, 'E')
        if any(isnan(data_nf.E(:)))
            warnings{end+1} = sprintf('E 필드에 NaN 값이 %d개 있습니다.', sum(isnan(data_nf.E(:))));
        end
        if any(isinf(data_nf.E(:)))
            warnings{end+1} = sprintf('E 필드에 Inf 값이 %d개 있습니다.', sum(isinf(data_nf.E(:))));
        end
    end
    
    % 결과 출력
    if ~isempty(errors)
        fprintf('오류:\n');
        for i = 1:length(errors)
            fprintf('  [ERROR] %s\n', errors{i});
        end
        error('데이터 유효성 검사 실패');
    end
    
    if ~isempty(warnings)
        fprintf('경고:\n');
        for i = 1:length(warnings)
            fprintf('  [WARNING] %s\n', warnings{i});
        end
    else
        fprintf('데이터 유효성 검사 통과\n');
    end
end

function validateFFData(data_ff)
    % Far-Field 데이터 유효성 검사
    %
    % 입력:
    %   data_ff - Far-Field 데이터 구조체
    
    fprintf('Far-Field 데이터 유효성 검사 중...\n');
    
    errors = {};
    warnings = {};
    
    % 필수 필드 확인
    required_fields = {'theta', 'phi', 'E_theta', 'E_phi'};
    for i = 1:length(required_fields)
        if ~isfield(data_ff, required_fields{i})
            errors{end+1} = sprintf('%s 필드가 없습니다.', required_fields{i});
        end
    end
    
    % 데이터 크기 일관성
    if isfield(data_ff, 'theta') && isfield(data_ff, 'phi') && ...
       isfield(data_ff, 'E_theta') && isfield(data_ff, 'E_phi')
        
        sizes = [length(data_ff.theta), length(data_ff.phi), ...
                 length(data_ff.E_theta), length(data_ff.E_phi)];
        
        if length(unique(sizes)) > 1
            warnings{end+1} = sprintf('데이터 크기 불일치: theta=%d, phi=%d, E_theta=%d, E_phi=%d', ...
                                      sizes(1), sizes(2), sizes(3), sizes(4));
        end
    end
    
    % NaN/Inf 확인
    fields_to_check = {'E_theta', 'E_phi'};
    for i = 1:length(fields_to_check)
        if isfield(data_ff, fields_to_check{i})
            field_data = data_ff.(fields_to_check{i});
            if any(isnan(field_data(:)))
                warnings{end+1} = sprintf('%s에 NaN 값이 %d개 있습니다.', ...
                                          fields_to_check{i}, sum(isnan(field_data(:))));
            end
            if any(isinf(field_data(:)))
                warnings{end+1} = sprintf('%s에 Inf 값이 %d개 있습니다.', ...
                                          fields_to_check{i}, sum(isinf(field_data(:))));
            end
        end
    end
    
    % 결과 출력
    if ~isempty(errors)
        fprintf('오류:\n');
        for i = 1:length(errors)
            fprintf('  [ERROR] %s\n', errors{i});
        end
        error('데이터 유효성 검사 실패');
    end
    
    if ~isempty(warnings)
        fprintf('경고:\n');
        for i = 1:length(warnings)
            fprintf('  [WARNING] %s\n', warnings{i});
        end
    else
        fprintf('데이터 유효성 검사 통과\n');
    end
end

function memory_info = checkMemoryUsage(data_size_bytes)
    % 메모리 사용량 확인 및 경고
    %
    % 입력:
    %   data_size_bytes - 예상 데이터 크기 (바이트)
    %
    % 출력:
    %   memory_info - 메모리 정보 구조체
    
    % Octave/MATLAB 호환 메모리 확인
    try
        if exist('memory', 'builtin') || exist('memory', 'file')
            [user, sys] = memory;
            available_memory = sys.PhysicalMemory.Available;
            total_memory = sys.PhysicalMemory.Total;
        else
            % Octave 또는 memory 함수가 없는 경우
            available_memory = 4 * 1024^3;  % 기본 4GB 가정
            total_memory = 8 * 1024^3;  % 기본 8GB 가정
        end
    catch
        available_memory = 4 * 1024^3;
        total_memory = 8 * 1024^3;
    end
    
    memory_info.available = available_memory;
    memory_info.total = total_memory;
    memory_info.required = data_size_bytes;
    memory_info.usage_percent = data_size_bytes / available_memory * 100;
    
    fprintf('메모리 사용량 예측:\n');
    fprintf('  필요 메모리: %.2f MB\n', data_size_bytes / 1024^2);
    fprintf('  사용 가능 메모리: %.2f MB\n', available_memory / 1024^2);
    fprintf('  사용률: %.1f%%\n', memory_info.usage_percent);
    
    if memory_info.usage_percent > 80
        warning('메모리 사용량이 높습니다. 처리 중 문제가 발생할 수 있습니다.');
    end
end

%% 배치 처리 함수
function results = batchProcessNF2FF(file_list, params, output_dir)
    % 여러 Near-Field 파일 일괄 처리
    %
    % 입력:
    %   file_list  - 처리할 파일 목록 (셀 배열)
    %   params     - 처리 파라미터 구조체
    %   output_dir - 출력 디렉토리
    %
    % 출력:
    %   results - 처리 결과 구조체 배열
    
    fprintf('========================================\n');
    fprintf('배치 처리 시작: %d 파일\n', length(file_list));
    fprintf('========================================\n');
    
    if ~exist(output_dir, 'dir')
        mkdir(output_dir);
    end
    
    n_files = length(file_list);
    results = struct('filename', cell(n_files, 1), ...
                     'success', cell(n_files, 1), ...
                     'directivity', cell(n_files, 1), ...
                     'hpbw', cell(n_files, 1), ...
                     'error_msg', cell(n_files, 1));
    
    for i = 1:n_files
        fprintf('\n[%d/%d] 처리 중: %s\n', i, n_files, file_list{i});
        
        results(i).filename = file_list{i};
        
        try
            % 파일 로드
            data_nf = loadCSVData(file_list{i});
            
            % NF2FF 변환
            data_ff = cylindricalNF2FF(data_nf, params);
            
            % 결과 분석
            D = calculateDirectivity(data_ff);
            [hpbw, ~] = calculateBeamwidth(data_ff, 0);
            
            results(i).success = true;
            results(i).directivity = D;
            results(i).hpbw = hpbw * 180 / pi;
            results(i).error_msg = '';
            
            % 결과 저장
            [~, name, ~] = fileparts(file_list{i});
            output_file = fullfile(output_dir, [name, '_ff.csv']);
            saveFFDataToCSV(output_file, data_ff);
            
            fprintf('  완료 - 지향성: %.2f dBi, HPBW: %.2f°\n', D, results(i).hpbw);
            
        catch ME
            results(i).success = false;
            results(i).directivity = NaN;
            results(i).hpbw = NaN;
            results(i).error_msg = ME.message;
            
            fprintf('  실패 - %s\n', ME.message);
        end
    end
    
    % 요약 출력
    fprintf('\n========================================\n');
    fprintf('배치 처리 완료\n');
    fprintf('  성공: %d/%d\n', sum([results.success]), n_files);
    fprintf('  실패: %d/%d\n', sum(~[results.success]), n_files);
    fprintf('========================================\n');
    
    % 요약 파일 저장
    summary_file = fullfile(output_dir, 'batch_summary.txt');
    fid = fopen(summary_file, 'w');
    fprintf(fid, 'Batch Processing Summary\n');
    fprintf(fid, 'Date: %s\n\n', datestr(now));
    fprintf(fid, '%-40s %-10s %-15s %-15s %s\n', 'Filename', 'Status', 'Directivity', 'HPBW', 'Error');
    fprintf(fid, '%s\n', repmat('-', 1, 100));
    
    for i = 1:n_files
        if results(i).success
            fprintf(fid, '%-40s %-10s %-15.2f %-15.2f %s\n', ...
                    results(i).filename, 'SUCCESS', results(i).directivity, results(i).hpbw, '');
        else
            fprintf(fid, '%-40s %-10s %-15s %-15s %s\n', ...
                    results(i).filename, 'FAILED', 'N/A', 'N/A', results(i).error_msg);
        end
    end
    
    fclose(fid);
    fprintf('요약 파일 저장: %s\n', summary_file);
end

%% 주파수 스윕 처리
function results = frequencySweepNF2FF(data_nf_freq, freq_list, params)
    % 다중 주파수 Near-Field 데이터 처리
    %
    % 입력:
    %   data_nf_freq - 주파수별 Near-Field 데이터 (셀 배열)
    %   freq_list    - 주파수 목록 (Hz)
    %   params       - 처리 파라미터 구조체
    %
    % 출력:
    %   results - 주파수별 결과 구조체 배열
    
    fprintf('========================================\n');
    fprintf('주파수 스윕 처리: %d 주파수\n', length(freq_list));
    fprintf('========================================\n');
    
    n_freq = length(freq_list);
    results = struct('frequency', cell(n_freq, 1), ...
                     'data_ff', cell(n_freq, 1), ...
                     'directivity', cell(n_freq, 1), ...
                     'hpbw_E', cell(n_freq, 1), ...
                     'hpbw_H', cell(n_freq, 1));
    
    for i = 1:n_freq
        freq = freq_list(i);
        fprintf('\n[%d/%d] 주파수: %.3f GHz\n', i, n_freq, freq / 1e9);
        
        % 해당 주파수 파라미터 업데이트
        params_freq = params;
        params_freq.frequency = freq;
        params_freq.k = 2 * pi * freq / 3e8;
        
        % NF2FF 변환
        data_ff = cylindricalNF2FF(data_nf_freq{i}, params_freq);
        
        % 결과 저장
        results(i).frequency = freq;
        results(i).data_ff = data_ff;
        results(i).directivity = calculateDirectivity(data_ff);
        [results(i).hpbw_E, ~] = calculateBeamwidth(data_ff, 0);
        [results(i).hpbw_H, ~] = calculateBeamwidth(data_ff, pi/2);
        
        fprintf('  지향성: %.2f dBi\n', results(i).directivity);
        fprintf('  HPBW (E-plane): %.2f°\n', results(i).hpbw_E * 180 / pi);
        fprintf('  HPBW (H-plane): %.2f°\n', results(i).hpbw_H * 180 / pi);
    end
    
    % 주파수 응답 플롯
    figure;
    
    subplot(2, 1, 1);
    plot(freq_list / 1e9, [results.directivity], 'b-o', 'LineWidth', 1.5, 'MarkerSize', 6);
    xlabel('Frequency (GHz)');
    ylabel('Directivity (dBi)');
    title('Directivity vs Frequency');
    grid on;
    
    subplot(2, 1, 2);
    plot(freq_list / 1e9, [results.hpbw_E] * 180 / pi, 'b-o', 'LineWidth', 1.5, 'MarkerSize', 6);
    hold on;
    plot(freq_list / 1e9, [results.hpbw_H] * 180 / pi, 'r-s', 'LineWidth', 1.5, 'MarkerSize', 6);
    hold off;
    xlabel('Frequency (GHz)');
    ylabel('HPBW (degrees)');
    title('Beamwidth vs Frequency');
    legend('E-plane', 'H-plane', 'Location', 'best');
    grid on;
    
    fprintf('\n주파수 스윕 처리 완료\n');
end

%% 오류 분석 및 불확도 추정
function uncertainty = estimateUncertainty(data_nf, params)
    % 측정 불확도 추정
    %
    % 입력:
    %   data_nf - Near-Field 측정 데이터
    %   params  - 측정 파라미터
    %
    % 출력:
    %   uncertainty - 불확도 구조체
    
    fprintf('========================================\n');
    fprintf('측정 불확도 추정\n');
    fprintf('========================================\n');
    
    % 불확도 요소들 (표준 불확도, k=1)
    
    % 1. 프로브 위치 불확도
    if isfield(params, 'position_accuracy')
        pos_accuracy = params.position_accuracy;  % 미터
    else
        pos_accuracy = 0.1e-3;  % 기본 0.1mm
    end
    
    lambda = 3e8 / params.frequency;
    u_position = (2 * pi / lambda) * pos_accuracy;  % 위상 오차 (rad)
    u_position_dB = 20 * log10(1 + u_position);  % dB로 변환 (근사)
    
    % 2. 프로브 정렬 불확도
    if isfield(params, 'alignment_accuracy')
        align_accuracy = params.alignment_accuracy;  % rad
    else
        align_accuracy = 0.5 * pi / 180;  % 기본 0.5도
    end
    u_alignment_dB = 0.1 * (align_accuracy * 180 / pi);  % 경험적 관계
    
    % 3. 수신기 선형성 불확도
    if isfield(params, 'receiver_linearity')
        u_linearity_dB = params.receiver_linearity;
    else
        u_linearity_dB = 0.1;  % 기본 0.1 dB
    end
    
    % 4. 케이블 플렉싱 불확도
    if isfield(params, 'cable_flexing')
        u_cable_dB = params.cable_flexing;
    else
        u_cable_dB = 0.05;  % 기본 0.05 dB
    end
    
    % 5. 다중 경로 반사 불확도
    if isfield(params, 'multipath_level')
        multipath_level = params.multipath_level;  % dB (반사 레벨)
    else
        multipath_level = -40;  % 기본 -40 dB
    end
    u_multipath_dB = 10^(multipath_level / 20);  % 선형으로 변환 후 dB 오차
    
    % 6. 룸 반사 불확도
    if isfield(params, 'room_reflection')
        u_room_dB = params.room_reflection;
    else
        u_room_dB = 0.1;  % 기본 0.1 dB
    end
    
    % 7. 프로브 패턴 불확도
    if isfield(params, 'probe_pattern_uncertainty')
        u_probe_dB = params.probe_pattern_uncertainty;
    else
        u_probe_dB = 0.2;  % 기본 0.2 dB
    end
    
    % 8. 트렁케이션 오차
    % 측정 영역 크기 분석
    if isfield(data_nf, 'z')
        z_range = max(data_nf.z) - min(data_nf.z);
        truncation_factor = z_range / (10 * lambda);
        if truncation_factor < 1
            u_truncation_dB = 0.5 / truncation_factor;  % 경험적
        else
            u_truncation_dB = 0.1;
        end
    else
        u_truncation_dB = 0.2;
    end
    
    % 9. 샘플링 불확도
    if isfield(data_nf, 'phi')
        phi_unique = unique(data_nf.phi);
        d_phi = mean(diff(sort(phi_unique)));
        
        % Nyquist 기준 대비 샘플링
        phi_nyquist = pi / (params.k * params.scan_radius);
        sampling_ratio = d_phi / phi_nyquist;
        
        if sampling_ratio > 1
            u_sampling_dB = 0.2 * sampling_ratio;
        else
            u_sampling_dB = 0.05;
        end
    else
        u_sampling_dB = 0.1;
    end
    
    % 10. 위상 드리프트 불확도
    if isfield(params, 'phase_drift')
        u_drift_dB = params.phase_drift;
    else
        u_drift_dB = 0.1;  % 기본 0.1 dB
    end
    
    % 개별 불확도 저장
    uncertainty.components.position = u_position_dB;
    uncertainty.components.alignment = u_alignment_dB;
    uncertainty.components.linearity = u_linearity_dB;
    uncertainty.components.cable = u_cable_dB;
    uncertainty.components.multipath = u_multipath_dB;
    uncertainty.components.room = u_room_dB;
    uncertainty.components.probe = u_probe_dB;
    uncertainty.components.truncation = u_truncation_dB;
    uncertainty.components.sampling = u_sampling_dB;
    uncertainty.components.drift = u_drift_dB;
    
    % 합성 표준 불확도 (RSS)
    u_combined = sqrt(u_position_dB^2 + u_alignment_dB^2 + u_linearity_dB^2 + ...
                      u_cable_dB^2 + u_multipath_dB^2 + u_room_dB^2 + ...
                      u_probe_dB^2 + u_truncation_dB^2 + u_sampling_dB^2 + ...
                      u_drift_dB^2);
    
    uncertainty.combined = u_combined;
    
    % 확장 불확도 (k=2, 95% 신뢰수준)
    uncertainty.expanded_k2 = 2 * u_combined;
    
    % 결과 출력
    fprintf('\n불확도 성분 (표준 불확도, k=1):\n');
    fprintf('  위치 오차:        %.3f dB\n', u_position_dB);
    fprintf('  정렬 오차:        %.3f dB\n', u_alignment_dB);
    fprintf('  수신기 선형성:    %.3f dB\n', u_linearity_dB);
    fprintf('  케이블 플렉싱:    %.3f dB\n', u_cable_dB);
    fprintf('  다중 경로:        %.3f dB\n', u_multipath_dB);
    fprintf('  룸 반사:          %.3f dB\n', u_room_dB);
    fprintf('  프로브 패턴:      %.3f dB\n', u_probe_dB);
    fprintf('  트렁케이션:       %.3f dB\n', u_truncation_dB);
    fprintf('  샘플링:           %.3f dB\n', u_sampling_dB);
    fprintf('  위상 드리프트:    %.3f dB\n', u_drift_dB);
    fprintf('\n합성 표준 불확도:   %.3f dB\n', u_combined);
    fprintf('확장 불확도 (k=2):  %.3f dB\n', uncertainty.expanded_k2);
    fprintf('========================================\n');
end

function [data_nf_corrected, drift_info] = correctPhaseDrift(data_nf, reference_points)
    % 위상 드리프트 보정
    %
    % 입력:
    %   data_nf          - Near-Field 측정 데이터
    %   reference_points - 참조점 인덱스 (측정 중 반복 측정된 점)
    %
    % 출력:
    %   data_nf_corrected - 드리프트 보정된 데이터
    %   drift_info        - 드리프트 정보
    
    fprintf('위상 드리프트 보정 중...\n');
    
    data_nf_corrected = data_nf;
    
    if nargin < 2 || isempty(reference_points)
        % 참조점이 없으면 첫 번째와 마지막 점 비교
        warning('참조점이 지정되지 않았습니다. 드리프트 추정만 수행합니다.');
        drift_info.estimated = true;
        drift_info.phase_drift = 0;
        return;
    end
    
    n_ref = length(reference_points);
    
    if n_ref < 2
        warning('참조점이 2개 미만입니다. 드리프트 보정을 수행할 수 없습니다.');
        drift_info.estimated = true;
        drift_info.phase_drift = 0;
        return;
    end
    
    % 참조점에서의 위상 추출
    ref_phases = zeros(n_ref, 1);
    ref_times = zeros(n_ref, 1);  % 측정 시간 또는 인덱스
    
    for i = 1:n_ref
        idx = reference_points(i);
        E_ref = data_nf.E(idx, :);
        ref_phases(i) = angle(E_ref(2) + 1j * E_ref(3));  % E_phi 또는 주 성분
        ref_times(i) = idx;  % 인덱스를 시간 대용으로 사용
    end
    
    % 위상 언래핑
    ref_phases = unwrap(ref_phases);
    
    % 선형 드리프트 추정
    p = polyfit(ref_times, ref_phases, 1);
    drift_rate = p(1);  % rad per index
    drift_offset = p(2);
    
    drift_info.drift_rate = drift_rate;
    drift_info.drift_offset = drift_offset;
    drift_info.total_drift = drift_rate * size(data_nf.E, 1);
    drift_info.estimated = false;
    
    fprintf('  드리프트율: %.4f rad/point\n', drift_rate);
    fprintf('  총 드리프트: %.2f rad (%.1f°)\n', drift_info.total_drift, drift_info.total_drift * 180 / pi);
    
    % 드리프트 보정 적용
    n_points = size(data_nf.E, 1);
    
    for i = 1:n_points
        phase_correction = drift_rate * i;
        correction_factor = exp(-1j * phase_correction);
        
        % 복소수로 변환하여 보정 후 다시 분리
        E_complex = data_nf.E(i, 2) + 1j * data_nf.E(i, 3);
        E_corrected = E_complex * correction_factor;
        
        data_nf_corrected.E(i, 2) = real(E_corrected);
        data_nf_corrected.E(i, 3) = imag(E_corrected);
    end
    
    fprintf('위상 드리프트 보정 완료\n');
end

%% 결과 보고서 생성
function generateReport(data_nf, data_ff, params, output_file)
    % 측정 결과 보고서 생성
    %
    % 입력:
    %   data_nf     - Near-Field 데이터
    %   data_ff     - Far-Field 데이터
    %   params      - 처리 파라미터
    %   output_file - 출력 파일 경로
    
    fprintf('결과 보고서 생성 중: %s\n', output_file);
    
    fid = fopen(output_file, 'w');
    
    if fid == -1
        error('보고서 파일을 생성할 수 없습니다: %s', output_file);
    end
    
    % 헤더
    fprintf(fid, '================================================================================\n');
    fprintf(fid, '                    NEAR-FIELD TO FAR-FIELD TRANSFORMATION REPORT\n');
    fprintf(fid, '================================================================================\n\n');
    fprintf(fid, 'Report Generated: %s\n\n', datestr(now));
    
    % 측정 파라미터
    fprintf(fid, '--------------------------------------------------------------------------------\n');
    fprintf(fid, '1. MEASUREMENT PARAMETERS\n');
    fprintf(fid, '--------------------------------------------------------------------------------\n');
    fprintf(fid, '  Frequency:           %.6f GHz\n', params.frequency / 1e9);
    fprintf(fid, '  Wavelength:          %.4f mm\n', 3e8 / params.frequency * 1000);
    fprintf(fid, '  Scan Type:           Cylindrical\n');
    
    if isfield(params, 'scan_radius')
        fprintf(fid, '  Scan Radius:         %.3f m\n', params.scan_radius);
    end
    
    fprintf(fid, '\n');
    
    % Near-Field 데이터 정보
    fprintf(fid, '--------------------------------------------------------------------------------\n');
    fprintf(fid, '2. NEAR-FIELD DATA SUMMARY\n');
    fprintf(fid, '--------------------------------------------------------------------------------\n');
    fprintf(fid, '  Total Points:        %d\n', size(data_nf.E, 1));
    
    if isfield(data_nf, 'phi')
        phi_unique = unique(data_nf.phi);
        fprintf(fid, '  Phi Points:          %d\n', length(phi_unique));
        fprintf(fid, '  Phi Range:           %.1f° to %.1f°\n', ...
                min(phi_unique) * 180 / pi, max(phi_unique) * 180 / pi);
    end
    
    if isfield(data_nf, 'z')
        z_unique = unique(data_nf.z);
        fprintf(fid, '  Z Points:            %d\n', length(z_unique));
        fprintf(fid, '  Z Range:             %.3f m to %.3f m\n', min(z_unique), max(z_unique));
    end
    
    % 전계 통계
    E_mag = sqrt(abs(data_nf.E(:, 2)).^2 + abs(data_nf.E(:, 3)).^2);
    fprintf(fid, '  E-field Max:         %.4e V/m\n', max(E_mag));
    fprintf(fid, '  E-field Min:         %.4e V/m\n', min(E_mag));
    fprintf(fid, '  E-field Mean:        %.4e V/m\n', mean(E_mag));
    fprintf(fid, '\n');
    
    % Far-Field 결과
    fprintf(fid, '--------------------------------------------------------------------------------\n');
    fprintf(fid, '3. FAR-FIELD RESULTS\n');
    fprintf(fid, '--------------------------------------------------------------------------------\n');
    
    % 지향성 계산
    D = calculateDirectivity(data_ff);
    fprintf(fid, '  Directivity:         %.2f dBi\n', D);
    
    % 빔폭 계산
    [hpbw_E, ~] = calculateBeamwidth(data_ff, 0);
    [hpbw_H, ~] = calculateBeamwidth(data_ff, pi/2);
    fprintf(fid, '  HPBW (E-plane):      %.2f°\n', hpbw_E * 180 / pi);
    fprintf(fid, '  HPBW (H-plane):      %.2f°\n', hpbw_H * 180 / pi);
    
    % 최대 방사 방향
    E_total = sqrt(abs(data_ff.E_theta).^2 + abs(data_ff.E_phi).^2);
    [~, max_idx] = max(E_total);
    fprintf(fid, '  Peak Direction:      Theta = %.2f°, Phi = %.2f°\n', ...
            data_ff.theta(max_idx) * 180 / pi, data_ff.phi(max_idx) * 180 / pi);
    
    % 사이드로브 레벨
    [sll_E, ~] = calculateSidelobeLevel(data_ff, 0);
    [sll_H, ~] = calculateSidelobeLevel(data_ff, pi/2);
    fprintf(fid, '  SLL (E-plane):       %.2f dB\n', sll_E);
    fprintf(fid, '  SLL (H-plane):       %.2f dB\n', sll_H);
    
    % 전방후방비
    idx_front = data_ff.theta < pi/2;
    idx_back = data_ff.theta >= pi/2;
    E_front_max = max(E_total(idx_front));
    E_back_max = max(E_total(idx_back));
    FBR = 20 * log10(E_front_max / (E_back_max + eps));
    fprintf(fid, '  Front-to-Back Ratio: %.2f dB\n', FBR);
    
    fprintf(fid, '\n');
    
    % 처리 정보
    fprintf(fid, '--------------------------------------------------------------------------------\n');
    fprintf(fid, '4. PROCESSING INFORMATION\n');
    fprintf(fid, '--------------------------------------------------------------------------------\n');
    fprintf(fid, '  Algorithm:           Cylindrical NF2FF (Plane Wave Expansion)\n');
    
    if isfield(params, 'n_modes')
        fprintf(fid, '  Number of Modes:     %d\n', params.n_modes);
    end
    
    if isfield(params, 'window_type')
        fprintf(fid, '  Window Function:     %s\n', params.window_type);
    else
        fprintf(fid, '  Window Function:     None (Rectangular)\n');
    end
    
    if isfield(params, 'zero_padding')
        fprintf(fid, '  Zero Padding:        %dx\n', params.zero_padding);
    end
    
    fprintf(fid, '\n');
    
    % 불확도 추정
    fprintf(fid, '--------------------------------------------------------------------------------\n');
    fprintf(fid, '5. UNCERTAINTY ESTIMATE\n');
    fprintf(fid, '--------------------------------------------------------------------------------\n');
    
    try
        uncertainty = estimateUncertainty(data_nf, params);
        fprintf(fid, '  Combined Std. Uncertainty:  %.3f dB\n', uncertainty.combined);
        fprintf(fid, '  Expanded Uncertainty (k=2): %.3f dB\n', uncertainty.expanded_k2);
        fprintf(fid, '\n  Uncertainty Components:\n');
        
        comp_names = fieldnames(uncertainty.components);
        for i = 1:length(comp_names)
            fprintf(fid, '    %-20s: %.3f dB\n', comp_names{i}, uncertainty.components.(comp_names{i}));
        end
    catch
        fprintf(fid, '  Uncertainty estimation not available.\n');
    end
    
    fprintf(fid, '\n');
    
    % Far-Field 데이터 요약
    fprintf(fid, '--------------------------------------------------------------------------------\n');
    fprintf(fid, '6. FAR-FIELD DATA SUMMARY\n');
    fprintf(fid, '--------------------------------------------------------------------------------\n');
    fprintf(fid, '  Total Points:        %d\n', length(data_ff.theta));
    
    theta_unique = unique(data_ff.theta);
    phi_unique = unique(data_ff.phi);
    fprintf(fid, '  Theta Points:        %d\n', length(theta_unique));
    fprintf(fid, '  Phi Points:          %d\n', length(phi_unique));
    fprintf(fid, '  Theta Range:         %.1f° to %.1f°\n', ...
            min(theta_unique) * 180 / pi, max(theta_unique) * 180 / pi);
    fprintf(fid, '  Phi Range:           %.1f° to %.1f°\n', ...
            min(phi_unique) * 180 / pi, max(phi_unique) * 180 / pi);
    
    fprintf(fid, '\n');
    
    % 푸터
    fprintf(fid, '================================================================================\n');
    fprintf(fid, '                              END OF REPORT\n');
    fprintf(fid, '================================================================================\n');
    
    fclose(fid);
    
    fprintf('보고서 생성 완료: %s\n', output_file);
end

function [sll, sll_angles] = calculateSidelobeLevel(data_ff, phi_cut)
    % 사이드로브 레벨 계산
    %
    % 입력:
    %   data_ff  - Far-Field 데이터 구조체
    %   phi_cut  - phi 컷 각도 (rad)
    %
    % 출력:
    %   sll        - 사이드로브 레벨 (dB, 음수)
    %   sll_angles - 첫 번째 사이드로브 각도
    
    % phi 컷에 해당하는 데이터 추출
    phi_unique = unique(data_ff.phi);
    [~, phi_idx] = min(abs(phi_unique - phi_cut));
    phi_selected = phi_unique(phi_idx);
    
    idx = abs(data_ff.phi - phi_selected) < 1e-10;
    theta_cut = data_ff.theta(idx);
    E_theta_cut = data_ff.E_theta(idx);
    E_phi_cut = data_ff.E_phi(idx);
    
    % 전계 크기
    E_total = sqrt(abs(E_theta_cut).^2 + abs(E_phi_cut).^2);
    
    % 정렬
    [theta_cut, sort_idx] = sort(theta_cut);
    E_total = E_total(sort_idx);
    
    % 정규화
    E_norm = E_total / max(E_total);
    E_dB = 20 * log10(E_norm + eps);
    
    % 메인 로브 피크 찾기
    [~, main_peak_idx] = max(E_norm);
    
    % 널 포인트 찾기 (메인 로브 양쪽)
    % 왼쪽 널
    null_left_idx = main_peak_idx;
    for i = main_peak_idx:-1:2
        if E_norm(i) < E_norm(i-1) && E_dB(i) < -3
            null_left_idx = i;
            break;
        end
    end
    
    % 오른쪽 널
    null_right_idx = main_peak_idx;
    for i = main_peak_idx:length(E_norm)-1
        if E_norm(i) < E_norm(i+1) && E_dB(i) < -3
            null_right_idx = i;
            break;
        end
    end
    
    % 사이드로브 영역에서 최대값 찾기
    sidelobes = [];
    sidelobe_angles = [];
    
    % 왼쪽 사이드로브
    if null_left_idx > 1
        [sl_max, sl_idx] = max(E_norm(1:null_left_idx-1));
        if sl_max > 0
            sidelobes = [sidelobes, sl_max];
            sidelobe_angles = [sidelobe_angles, theta_cut(sl_idx)];
        end
    end
    
    % 오른쪽 사이드로브
    if null_right_idx < length(E_norm)
        [sl_max, sl_idx] = max(E_norm(null_right_idx+1:end));
        if sl_max > 0
            sidelobes = [sidelobes, sl_max];
            sidelobe_angles = [sidelobe_angles, theta_cut(null_right_idx + sl_idx)];
        end
    end
    
    % 최대 사이드로브 레벨
    if ~isempty(sidelobes)
        [max_sl, max_sl_idx] = max(sidelobes);
        sll = 20 * log10(max_sl);
        sll_angles = sidelobe_angles(max_sl_idx);
    else
        sll = -40;  % 사이드로브를 찾지 못한 경우
        sll_angles = NaN;
    end
end

%% 메인 실행 함수 (예제)
function runNF2FFExample()
    % NF2FF 변환 예제 실행
    %
    % 이 함수는 전체 워크플로우를 시연합니다.
    
    fprintf('========================================\n');
    fprintf('NF2FF 변환 예제 시작\n');
    fprintf('========================================\n\n');
    
    %% 1. 파라미터 설정
    fprintf('1. 파라미터 설정\n');
    
    params.frequency = 10e9;  % 10 GHz
    params.c = 3e8;
    params.lambda = params.c / params.frequency;
    params.k = 2 * pi / params.lambda;
    params.scan_radius = 0.5;  % 50 cm
    
    % 측정 그리드
    params.phi_points = 360;
    params.z_points = 101;
    params.z_range = [-0.5, 0.5];  % -50cm to +50cm
    
    % 처리 옵션
    params.window_type = 'hanning';
    params.zero_padding = 2;
    params.n_modes = 50;
    
    fprintf('  주파수: %.2f GHz\n', params.frequency / 1e9);
    fprintf('  파장: %.2f mm\n', params.lambda * 1000);
    fprintf('  스캔 반경: %.2f m\n', params.scan_radius);
    
    %% 2. 테스트 데이터 생성 (실제로는 측정 데이터 로드)
    fprintf('\n2. 테스트 데이터 생성\n');
    
    data_nf = generateTestNFData(params);
    
    fprintf('  생성된 포인트 수: %d\n', size(data_nf.E, 1));
    
    %% 3. 데이터 유효성 검사
    fprintf('\n3. 데이터 유효성 검사\n');
    
    validateNFData(data_nf, 'cylindrical');
    
    %% 4. NF2FF 변환
    fprintf('\n4. NF2FF 변환\n');
    
    data_ff = cylindricalNF2FF(data_nf, params);
    
    %% 5. 결과 분석
    fprintf('\n5. 결과 분석\n');
    
    % 지향성
    D = calculateDirectivity(data_ff);
    fprintf('  지향성: %.2f dBi\n', D);
    
    % 빔폭
    [hpbw_E, fnbw_E] = calculateBeamwidth(data_ff, 0);
    [hpbw_H, fnbw_H] = calculateBeamwidth(data_ff, pi/2);
    fprintf('  HPBW (E-plane): %.2f°\n', hpbw_E * 180 / pi);
    fprintf('  HPBW (H-plane): %.2f°\n', hpbw_H * 180 / pi);
    
    % 사이드로브 레벨
    [sll_E, ~] = calculateSidelobeLevel(data_ff, 0);
    [sll_H, ~] = calculateSidelobeLevel(data_ff, pi/2);
    fprintf('  SLL (E-plane): %.2f dB\n', sll_E);
    fprintf('  SLL (H-plane): %.2f dB\n', sll_H);
    
    %% 6. 플롯 생성
    fprintf('\n6. 플롯 생성\n');
    
    % 2D 패턴 (극좌표)
    plotPattern2D(data_ff, 0, 'polar');
    title('E-plane Pattern (Polar)');
    
    plotPattern2D(data_ff, pi/2, 'polar');
    title('H-plane Pattern (Polar)');
    
    % 2D 패턴 (직교좌표)
    plotPattern2D(data_ff, 0, 'rectangular');
    title('E-plane Pattern (Rectangular)');
    
    % 3D 패턴
    plotPattern3D(data_ff, 'total');
    
    % Co-pol/Cross-pol
    plotCoPolarCrossPolar(data_ff, 0, 'linear_v');
    
    %% 7. 불확도 추정
    fprintf('\n7. 불확도 추정\n');
    
    params.position_accuracy = 0.1e-3;  % 0.1 mm
    params.alignment_accuracy = 0.5 * pi / 180;  % 0.5도
    params.receiver_linearity = 0.1;  % dB
    
    uncertainty = estimateUncertainty(data_nf, params);
    
    %% 8. 보고서 생성
    fprintf('\n8. 보고서 생성\n');
    
    generateReport(data_nf, data_ff, params, 'nf2ff_report.txt');
    
    %% 9. 데이터 저장
    fprintf('\n9. 데이터 저장\n');
    
    saveFFDataToCSV('far_field_result.csv', data_ff);
    
    fprintf('\n========================================\n');
    fprintf('NF2FF 변환 예제 완료\n');
    fprintf('========================================\n');
end

function data_nf = generateTestNFData(params)
    % 테스트용 Near-Field 데이터 생성
    % (가상의 다이폴 안테나 시뮬레이션)
    %
    % 입력:
    %   params - 파라미터 구조체
    %
    % 출력:
    %   data_nf - Near-Field 데이터 구조체
    
    fprintf('테스트 Near-Field 데이터 생성 중...\n');
    
    % 그리드 생성
    phi_vec = linspace(0, 2*pi * (params.phi_points - 1) / params.phi_points, params.phi_points);
    z_vec = linspace(params.z_range(1), params.z_range(2), params.z_points);
    
    [PHI, Z] = meshgrid(phi_vec, z_vec);
    
    n_points = numel(PHI);
    
    % 데이터 구조체 초기화
    data_nf.phi = PHI(:);
    data_nf.z = Z(:);
    data_nf.r = params.scan_radius * ones(n_points, 1);
    data_nf.E = zeros(n_points, 4);  % [r, phi, z] 또는 [x, y, z] + magnitude
    
    % 가상 안테나 파라미터 (수직 다이폴)
    dipole_length = params.lambda / 2;
    I0 = 1;  % 전류 크기
    
    k = params.k;
    r0 = params.scan_radius;
    eta = 377;  % 자유 공간 임피던스
    
    for i = 1:n_points
        phi = data_nf.phi(i);
        z = data_nf.z(i);
        rho = r0;
        
        % 다이폴 중심에서 관측점까지 거리
        R = sqrt(rho^2 + z^2);
        theta = atan2(rho, z);
        
        % 다이폴 복사 패턴 (근역장 근사)
        % 반파장 다이폴의 전계
        if abs(sin(theta)) > 1e-10
            F_theta = cos(k * dipole_length/2 * cos(theta)) - cos(k * dipole_length/2);
            F_theta = F_theta / sin(theta);
        else
            F_theta = 0;
        end
        
        % 전계 계산
        E_theta = 1j * eta * k * I0 * exp(-1j * k * R) / (4 * pi * R) * F_theta;
        E_phi = 0;  % 다이폴은 phi 성분 없음
        
        % 구면 좌표를 원통 좌표로 변환
        % E_rho = E_theta * cos(theta)
        % E_z = -E_theta * sin(theta)
        E_rho = E_theta * sin(theta);
        E_z_field = E_theta * cos(theta);
        
        % 데이터 저장 (실수부와 허수부 또는 크기와 위상)
        data_nf.E(i, 1) = abs(E_rho);
        data_nf.E(i, 2) = angle(E_rho);
        data_nf.E(i, 3) = abs(E_z_field);
        data_nf.E(i, 4) = angle(E_z_field);
    end
    
    % 노이즈 추가 (실제 측정 시뮬레이션)
    noise_level = 0.01;  % 1% 노이즈
    data_nf.E(:, 1) = data_nf.E(:, 1) .* (1 + noise_level * randn(n_points, 1));
    data_nf.E(:, 3) = data_nf.E(:, 3) .* (1 + noise_level * randn(n_points, 1));
    data_nf.E(:, 2) = data_nf.E(:, 2) + noise_level * randn(n_points, 1);
    data_nf.E(:, 4) = data_nf.E(:, 4) + noise_level * randn(n_points, 1);
    
    % 메타데이터
    data_nf.frequency = params.frequency;
    data_nf.scan_type = 'cylindrical';
    data_nf.scan_radius = params.scan_radius;
    
    fprintf('테스트 데이터 생성 완료: %d 포인트\n', n_points);
end

%% 추가 시각화 함수
function plotNFData(data_nf, component, plot_type)
    % Near-Field 데이터 시각화
    %
    % 입력:
    %   data_nf   - Near-Field 데이터 구조체
    %   component - 플롯할 성분: 'magnitude', 'phase', 'real', 'imag'
    %   plot_type - 플롯 유형: 'surface', 'contour', 'image'
    
    if nargin < 2
        component = 'magnitude';
    end
    if nargin < 3
        plot_type = 'surface';
    end
    
    % 고유 좌표값 추출
    phi_unique = unique(data_nf.phi);
    z_unique = unique(data_nf.z);
    
    n_phi = length(phi_unique);
    n_z = length(z_unique);
    
    % 데이터 재구성
    E_mag = sqrt(data_nf.E(:, 1).^2 + data_nf.E(:, 3).^2);
    E_phase = atan2(data_nf.E(:, 3), data_nf.E(:, 1));
    
    switch lower(component)
        case 'magnitude'
            plot_data = E_mag;
            title_str = 'Near-Field Magnitude';
            cbar_label = '|E| (V/m)';
        case 'phase'
            plot_data = E_phase * 180 / pi;
            title_str = 'Near-Field Phase';
            cbar_label = 'Phase (degrees)';
        case 'magnitude_db'
            plot_data = 20 * log10(E_mag / max(E_mag) + eps);
            title_str = 'Near-Field Magnitude (dB)';
            cbar_label = 'Normalized |E| (dB)';
        otherwise
            plot_data = E_mag;
            title_str = 'Near-Field Magnitude';
            cbar_label = '|E| (V/m)';
    end
    
    % 2D 행렬로 변환
    data_2d = reshape(plot_data, n_z, n_phi);
    
    [PHI_grid, Z_grid] = meshgrid(phi_unique * 180 / pi, z_unique * 1000);  % 도, mm 단위
    
    figure;
    
    switch lower(plot_type)
        case 'surface'
            surf(PHI_grid, Z_grid, data_2d);
            shading interp;
            xlabel('Phi (degrees)');
            ylabel('Z (mm)');
            zlabel(cbar_label);
            colorbar;
            view(45, 30);
            
        case 'contour'
            contourf(PHI_grid, Z_grid, data_2d, 20);
            xlabel('Phi (degrees)');
            ylabel('Z (mm)');
            colorbar;
            c = colorbar;
            c.Label.String = cbar_label;
            
        case 'image'
            imagesc(phi_unique * 180 / pi, z_unique * 1000, data_2d);
            xlabel('Phi (degrees)');
            ylabel('Z (mm)');
            colorbar;
            c = colorbar;
            c.Label.String = cbar_label;
            axis xy;
            
        otherwise
            imagesc(phi_unique * 180 / pi, z_unique * 1000, data_2d);
            xlabel('Phi (degrees)');
            ylabel('Z (mm)');
            colorbar;
            axis xy;
    end
    
    title(title_str);
    grid on;
end

function plotPatternComparison(data_ff_list, labels, phi_cut, plot_type)
    % 여러 패턴 비교 플롯
    %
    % 입력:
    %   data_ff_list - Far-Field 데이터 셀 배열
    %   labels       - 범례 라벨 셀 배열
    %   phi_cut      - phi 컷 각도 (rad)
    %   plot_type    - 'polar' 또는 'rectangular'
    
    if nargin < 3
        phi_cut = 0;
    end
    if nargin < 4
        plot_type = 'rectangular';
    end
    
    n_patterns = length(data_ff_list);
    colors = lines(n_patterns);
    
    figure;
    
    if strcmpi(plot_type, 'polar')
        % 극좌표 플롯
        hold on;
        
        for i = 1:n_patterns
            data_ff = data_ff_list{i};
            
            % 컷 데이터 추출
            phi_unique = unique(data_ff.phi);
            [~, phi_idx] = min(abs(phi_unique - phi_cut));
            phi_selected = phi_unique(phi_idx);
            
            idx = abs(data_ff.phi - phi_selected) < 1e-10;
            theta_cut = data_ff.theta(idx);
            E_theta_cut = data_ff.E_theta(idx);
            E_phi_cut = data_ff.E_phi(idx);
            
            E_total = sqrt(abs(E_theta_cut).^2 + abs(E_phi_cut).^2);
            E_norm = E_total / max(E_total);
            E_dB = 20 * log10(E_norm + eps);
            E_dB(E_dB < -40) = -40;
            
            % 정규화하여 0~1 범위로 변환
            r_plot = (E_dB + 40) / 40;
            
            polarplot(theta_cut, r_plot, 'Color', colors(i, :), 'LineWidth', 1.5);
        end
        
        legend(labels, 'Location', 'best');
        title(sprintf('Pattern Comparison (Phi = %.0f°)', phi_cut * 180 / pi));
        
    else
        % 직교좌표 플롯
        hold on;
        
        for i = 1:n_patterns
            data_ff = data_ff_list{i};
            
            % 컷 데이터 추출
            phi_unique = unique(data_ff.phi);
            [~, phi_idx] = min(abs(phi_unique - phi_cut));
            phi_selected = phi_unique(phi_idx);
            
            idx = abs(data_ff.phi - phi_selected) < 1e-10;
            theta_cut = data_ff.theta(idx);
            E_theta_cut = data_ff.E_theta(idx);
            E_phi_cut = data_ff.E_phi(idx);
            
            E_total = sqrt(abs(E_theta_cut).^2 + abs(E_phi_cut).^2);
            E_norm = E_total / max(E_total);
            E_dB = 20 * log10(E_norm + eps);
            
            [theta_sorted, sort_idx] = sort(theta_cut);
            E_dB_sorted = E_dB(sort_idx);
            
            plot(theta_sorted * 180 / pi, E_dB_sorted, 'Color', colors(i, :), 'LineWidth', 1.5);
        end
        
        hold off;
        
        xlabel('Theta (degrees)');
        ylabel('Normalized Pattern (dB)');
        title(sprintf('Pattern Comparison (Phi = %.0f°)', phi_cut * 180 / pi));
        legend(labels, 'Location', 'best');
        grid on;
        xlim([0, 180]);
        ylim([-40, 0]);
    end
end

function plotApertureDist(data_ff, method)
    % 개구면 분포 역산 및 플롯
    %
    % 입력:
    %   data_ff - Far-Field 데이터
    %   method  - 역산 방법: 'fft' 또는 'direct'
    
    if nargin < 2
        method = 'fft';
    end
    
    fprintf('개구면 분포 계산 중...\n');
    
    % 고유 좌표값
    theta_unique = unique(data_ff.theta);
    phi_unique = unique(data_ff.phi);
    
    n_theta = length(theta_unique);
    n_phi = length(phi_unique);
    
    % 2D 배열로 재구성
    E_theta_2d = reshape(data_ff.E_theta, n_theta, n_phi);
    E_phi_2d = reshape(data_ff.E_phi, n_theta, n_phi);
    
    % 전체 전계 크기
    E_total_2d = sqrt(abs(E_theta_2d).^2 + abs(E_phi_2d).^2);
    
    switch lower(method)
        case 'fft'
            % FFT 기반 역산 (근사)
            % Far-Field는 개구면의 푸리에 변환과 관련
            
            % 2D IFFT
            aperture_dist = ifft2(ifftshift(E_total_2d));
            aperture_dist = fftshift(aperture_dist);
            
        case 'direct'
            % 직접 적분 방법 (계산량 많음)
            % 개구면 크기 설정
            aperture_size = 10 * 3e8 / 10e9;  % 10 파장
            n_aperture = 64;
            
            x_ap = linspace(-aperture_size/2, aperture_size/2, n_aperture);
            y_ap = linspace(-aperture_size/2, aperture_size/2, n_aperture);
            [X_ap, Y_ap] = meshgrid(x_ap, y_ap);
            
            aperture_dist = zeros(n_aperture, n_aperture);
            
            k = 2 * pi * 10e9 / 3e8;  % 예시 주파수
            
            for ix = 1:n_aperture
                for iy = 1:n_aperture
                    x = X_ap(ix, iy);
                    y = Y_ap(ix, iy);
                    
                    % 각 개구면 점에서 모든 Far-Field 방향으로의 기여 합산
                    integral_sum = 0;
                    
                    for it = 1:n_theta
                        for ip = 1:n_phi
                            theta = theta_unique(it);
                            phi = phi_unique(ip);
                            
                            kx = k * sin(theta) * cos(phi);
                            ky = k * sin(theta) * sin(phi);
                            
                            phase_factor = exp(1j * (kx * x + ky * y));
                            integral_sum = integral_sum + E_total_2d(it, ip) * phase_factor * sin(theta);
                        end
                    end
                    
                    aperture_dist(ix, iy) = integral_sum;
                end
                
                % 진행 상황 표시
                if mod(ix, 10) == 0
                    fprintf('  개구면 계산 진행: %d/%d\n', ix, n_aperture);
                end
            end
            
            x_ap = x_ap * 1000;  % mm로 변환
            y_ap = y_ap * 1000;
            
        otherwise
            method = 'fft';
            aperture_dist = ifft2(ifftshift(E_total_2d));
            aperture_dist = fftshift(aperture_dist);
    end
    
    % 플롯
    figure;
    
    subplot(1, 2, 1);
    if strcmpi(method, 'fft')
        imagesc(1:n_phi, 1:n_theta, abs(aperture_dist));
        xlabel('Index (Phi direction)');
        ylabel('Index (Theta direction)');
    else
        imagesc(x_ap, y_ap, abs(aperture_dist));
        xlabel('X (mm)');
        ylabel('Y (mm)');
    end
    title('Aperture Distribution (Magnitude)');
    colorbar;
    axis equal tight;
    
    subplot(1, 2, 2);
    if strcmpi(method, 'fft')
        imagesc(1:n_phi, 1:n_theta, angle(aperture_dist) * 180 / pi);
        xlabel('Index (Phi direction)');
        ylabel('Index (Theta direction)');
    else
        imagesc(x_ap, y_ap, angle(aperture_dist) * 180 / pi);
        xlabel('X (mm)');
        ylabel('Y (mm)');
    end
    title('Aperture Distribution (Phase)');
    colorbar;
    colormap(gca, 'hsv');
    axis equal tight;
    
    fprintf('개구면 분포 계산 완료\n');
end

%% 프로브 보정 함수
function data_nf_corrected = applyProbeCorrection(data_nf, probe_pattern, params)
    % 프로브 패턴 보정 적용
    %
    % 입력:
    %   data_nf       - Near-Field 측정 데이터
    %   probe_pattern - 프로브 패턴 데이터 구조체
    %   params        - 파라미터 구조체
    %
    % 출력:
    %   data_nf_corrected - 프로브 보정된 Near-Field 데이터
    
    fprintf('프로브 보정 적용 중...\n');
    
    data_nf_corrected = data_nf;
    
    % 프로브 패턴 데이터 확인
    if ~isfield(probe_pattern, 'theta') || ~isfield(probe_pattern, 'E_theta')
        warning('프로브 패턴 데이터가 불완전합니다. 보정을 건너뜁니다.');
        return;
    end
    
    % 프로브 패턴 보간 함수 생성
    probe_theta = probe_pattern.theta;
    probe_E = sqrt(abs(probe_pattern.E_theta).^2 + abs(probe_pattern.E_phi).^2);
    probe_E_norm = probe_E / max(probe_E);
    
    % 프로브 패턴을 복소수로 표현 (위상 포함)
    if isfield(probe_pattern, 'phase_theta')
        probe_complex = probe_E_norm .* exp(1j * probe_pattern.phase_theta);
    else
        probe_complex = probe_E_norm;
    end
    
    n_points = size(data_nf.E, 1);
    
    for i = 1:n_points
        % 측정 점에서 프로브 방향 계산
        phi_meas = data_nf.phi(i);
        z_meas = data_nf.z(i);
        r_meas = data_nf.r(i);
        
        % 프로브 좌표계에서의 각도 (간략화된 계산)
        theta_probe = atan2(r_meas, z_meas);
        
        % 프로브 패턴 보간
        probe_response = interp1(probe_theta, probe_complex, theta_probe, 'linear', 1);
        
        % 보정 적용 (나눗셈)
        if abs(probe_response) > 0.01  % 너무 작은 값 방지
            correction_factor = 1 / probe_response;
        else
            correction_factor = 1;
        end
        
        % 전계 보정
        E_complex = data_nf.E(i, 1) .* exp(1j * data_nf.E(i, 2));
        E_corrected = E_complex * correction_factor;
        
        data_nf_corrected.E(i, 1) = abs(E_corrected);
        data_nf_corrected.E(i, 2) = angle(E_corrected);
        
        % 다른 성분도 있으면 보정
        if size(data_nf.E, 2) >= 4
            E_complex_2 = data_nf.E(i, 3) .* exp(1j * data_nf.E(i, 4));
            E_corrected_2 = E_complex_2 * correction_factor;
            
            data_nf_corrected.E(i, 3) = abs(E_corrected_2);
            data_nf_corrected.E(i, 4) = angle(E_corrected_2);
        end
    end
    
    fprintf('프로브 보정 완료\n');
end

function probe_pattern = loadProbePattern(filename)
    % 프로브 패턴 파일 로드
    %
    % 입력:
    %   filename - 프로브 패턴 파일 경로
    %
    % 출력:
    %   probe_pattern - 프로브 패턴 구조체
    
    fprintf('프로브 패턴 로드 중: %s\n', filename);
    
    % 파일 확장자 확인
    [~, ~, ext] = fileparts(filename);
    
    switch lower(ext)
        case '.csv'
            data = readmatrix(filename);
            
            probe_pattern.theta = data(:, 1) * pi / 180;  % 도 -> 라디안
            probe_pattern.E_theta = data(:, 2);
            
            if size(data, 2) >= 3
                probe_pattern.phase_theta = data(:, 3) * pi / 180;
            end
            
            if size(data, 2) >= 4
                probe_pattern.E_phi = data(:, 4);
            else
                probe_pattern.E_phi = zeros(size(probe_pattern.E_theta));
            end
            
        case '.mat'
            loaded = load(filename);
            if isfield(loaded, 'probe_pattern')
                probe_pattern = loaded.probe_pattern;
            else
                error('MAT 파일에 probe_pattern 구조체가 없습니다.');
            end
            
        otherwise
            error('지원하지 않는 파일 형식: %s', ext);
    end
    
    fprintf('프로브 패턴 로드 완료: %d 포인트\n', length(probe_pattern.theta));
end

function probe_pattern = generateIdealProbePattern(probe_type, frequency)
    % 이상적인 프로브 패턴 생성
    %
    % 입력:
    %   probe_type - 프로브 유형: 'dipole', 'horn', 'owg' (open waveguide)
    %   frequency  - 주파수 (Hz)
    %
    % 출력:
    %   probe_pattern - 프로브 패턴 구조체
    
    fprintf('이상적인 프로브 패턴 생성: %s\n', probe_type);
    
    theta = linspace(0, pi, 181)';
    lambda = 3e8 / frequency;
    k = 2 * pi / lambda;
    
    switch lower(probe_type)
        case 'dipole'
            % 반파장 다이폴 패턴
            L = lambda / 2;
            
            E_pattern = zeros(size(theta));
            for i = 1:length(theta)
                if abs(sin(theta(i))) > 1e-10
                    E_pattern(i) = (cos(k * L/2 * cos(theta(i))) - cos(k * L/2)) / sin(theta(i));
                else
                    E_pattern(i) = 0;
                end
            end
            
        case 'horn'
            % 간단한 혼 안테나 패턴 (코사인 근사)
            E_pattern = cos(theta).^1.5;
            E_pattern(theta > pi/2) = 0;
            
        case 'owg'
            % 개방 도파관 패턴
            % 직사각형 개구의 근사
            a = 0.7 * lambda;  % 넓은 쪽
            b = 0.3 * lambda;  % 좁은 쪽
            
            E_pattern = zeros(size(theta));
            
            for i = 1:length(theta)
                u = k * a/2 * sin(theta(i));
                v = k * b/2 * sin(theta(i));
                
                if abs(u) > 1e-10
                    sinc_u = sin(u) / u;
                else
                    sinc_u = 1;
                end
                
                if abs(v) > 1e-10
                    sinc_v = sin(v) / v;
                else
                    sinc_v = 1;
                end
                
                E_pattern(i) = sinc_u * sinc_v * (1 + cos(theta(i))) / 2;
            end
            
        case 'isotropic'
            % 등방성 (보정 없음)
            E_pattern = ones(size(theta));
            
        otherwise
            warning('알 수 없는 프로브 유형: %s. 등방성으로 설정합니다.', probe_type);
            E_pattern = ones(size(theta));
    end
    
    % 정규화
    E_pattern = abs(E_pattern);
    E_pattern = E_pattern / max(E_pattern);
    
    probe_pattern.theta = theta;
    probe_pattern.E_theta = E_pattern;
    probe_pattern.E_phi = zeros(size(theta));
    probe_pattern.phase_theta = zeros(size(theta));
    probe_pattern.type = probe_type;
    probe_pattern.frequency = frequency;
    
    fprintf('프로브 패턴 생성 완료\n');
end

%% 좌표 변환 유틸리티
function [x, y, z] = sphericalToCartesian(r, theta, phi)
    % 구면 좌표를 직교 좌표로 변환
    %
    % 입력:
    %   r, theta, phi - 구면 좌표
    %
    % 출력:
    %   x, y, z - 직교 좌표
    
    x = r .* sin(theta) .* cos(phi);
    y = r .* sin(theta) .* sin(phi);
    z = r .* cos(theta);
end

function [r, theta, phi] = cartesianToSpherical(x, y, z)
    % 직교 좌표를 구면 좌표로 변환
    %
    % 입력:
    %   x, y, z - 직교 좌표
    %
    % 출력:
    %   r, theta, phi - 구면 좌표
    
    r = sqrt(x.^2 + y.^2 + z.^2);
    theta = acos(z ./ (r + eps));
    phi = atan2(y, x);
    phi(phi < 0) = phi(phi < 0) + 2 * pi;
end

function [rho, phi, z] = cartesianToCylindrical(x, y, z_in)
    % 직교 좌표를 원통 좌표로 변환
    %
    % 입력:
    %   x, y, z_in - 직교 좌표
    %
    % 출력:
    %   rho, phi, z - 원통 좌표
    
    rho = sqrt(x.^2 + y.^2);
    phi = atan2(y, x);
    phi(phi < 0) = phi(phi < 0) + 2 * pi;
    z = z_in;
end

function [x, y, z] = cylindricalToCartesian(rho, phi, z_in)
    % 원통 좌표를 직교 좌표로 변환
    %
    % 입력:
    %   rho, phi, z_in - 원통 좌표
    %
    % 출력:
    %   x, y, z - 직교 좌표
    
    x = rho .* cos(phi);
    y = rho .* sin(phi);
    z = z_in;
end

function E_cart = sphericalToCartesianVector(E_r, E_theta, E_phi, theta, phi)
    % 구면 좌표계 벡터를 직교 좌표계로 변환
    %
    % 입력:
    %   E_r, E_theta, E_phi - 구면 좌표계 전계 성분
    %   theta, phi          - 각도
    %
    % 출력:
    %   E_cart - [Ex, Ey, Ez] 직교 좌표계 전계
    
    % 변환 행렬 적용
    sin_theta = sin(theta);
    cos_theta = cos(theta);
    sin_phi = sin(phi);
    cos_phi = cos(phi);
    
    Ex = E_r .* sin_theta .* cos_phi + E_theta .* cos_theta .* cos_phi - E_phi .* sin_phi;
    Ey = E_r .* sin_theta .* sin_phi + E_theta .* cos_theta .* sin_phi + E_phi .* cos_phi;
    Ez = E_r .* cos_theta - E_theta .* sin_theta;
    
    E_cart = [Ex(:), Ey(:), Ez(:)];
end

function [E_r, E_theta, E_phi] = cartesianToSphericalVector(Ex, Ey, Ez, theta, phi)
    % 직교 좌표계 벡터를 구면 좌표계로 변환
    %
    % 입력:
    %   Ex, Ey, Ez - 직교 좌표계 전계 성분
    %   theta, phi - 각도
    %
    % 출력:
    %   E_r, E_theta, E_phi - 구면 좌표계 전계 성분
    
    sin_theta = sin(theta);
    cos_theta = cos(theta);
    sin_phi = sin(phi);
    cos_phi = cos(phi);
    
    E_r = Ex .* sin_theta .* cos_phi + Ey .* sin_theta .* sin_phi + Ez .* cos_theta;
    E_theta = Ex .* cos_theta .* cos_phi + Ey .* cos_theta .* sin_phi - Ez .* sin_theta;
    E_phi = -Ex .* sin_phi + Ey .* cos_phi;
end

%% 안테나 특성 분석 함수
function gain = calculateGain(data_ff, efficiency)
    % 이득(Gain) 계산
    %
    % 입력:
    %   data_ff    - Far-Field 데이터 구조체
    %   efficiency - 안테나 효율 (0~1), 기본값 1
    %
    % 출력:
    %   gain - 이득 (dBi)
    
    if nargin < 2
        efficiency = 1;
    end
    
    D = calculateDirectivity(data_ff);
    D_linear = 10^(D / 10);
    
    gain_linear = efficiency * D_linear;
    gain = 10 * log10(gain_linear);
    
    fprintf('이득: %.2f dBi (효율 = %.1f%%)\n', gain, efficiency * 100);
end

function [eff_rad, eff_total] = estimateEfficiency(data_ff, P_input, frequency)
    % 효율 추정
    %
    % 입력:
    %   data_ff   - Far-Field 데이터 구조체
    %   P_input   - 입력 전력 (W)
    %   frequency - 주파수 (Hz)
    %
    % 출력:
    %   eff_rad   - 복사 효율
    %   eff_total - 전체 효율
    
    fprintf('효율 추정 중...\n');
    
    % 총 복사 전력 계산
    P_rad = calculateTotalRadiatedPower(data_ff, frequency);
    
    % 복사 효율
    eff_rad = P_rad / P_input;
    
    % 전체 효율 (반사 손실 미포함 시 동일)
    eff_total = eff_rad;
    
    fprintf('  복사 전력: %.4f W\n', P_rad);
    fprintf('  입력 전력: %.4f W\n', P_input);
    fprintf('  복사 효율: %.1f%%\n', eff_rad * 100);
end

function P_rad = calculateTotalRadiatedPower(data_ff, frequency)
    % 총 복사 전력 계산
    %
    % 입력:
    %   data_ff   - Far-Field 데이터 구조체
    %   frequency - 주파수 (Hz)
    %
    % 출력:
    %   P_rad - 총 복사 전력 (W)
    
    eta = 377;  % 자유 공간 임피던스
    
    theta_unique = unique(data_ff.theta);
    phi_unique = unique(data_ff.phi);
    
    n_theta = length(theta_unique);
    n_phi = length(phi_unique);
    
    % 2D 배열로 재구성
    E_theta_2d = reshape(data_ff.E_theta, n_theta, n_phi);
    E_phi_2d = reshape(data_ff.E_phi, n_theta, n_phi);
    
    % 전력 밀도
    U = (abs(E_theta_2d).^2 + abs(E_phi_2d).^2) / (2 * eta);
    
    % 적분
    P_rad = 0;
    
    for i = 1:n_theta - 1
        for j = 1:n_phi - 1
            d_theta = theta_unique(i + 1) - theta_unique(i);
            d_phi = phi_unique(j + 1) - phi_unique(j);
            
            theta_mid = (theta_unique(i) + theta_unique(i + 1)) / 2;
            U_mid = (U(i, j) + U(i + 1, j) + U(i, j + 1) + U(i + 1, j + 1)) / 4;
            
            P_rad = P_rad + U_mid * sin(theta_mid) * d_theta * d_phi;
        end
    end
end

function [axial_ratio, tilt_angle, sense] = calculatePolarization(data_ff, theta_dir, phi_dir)
    % 편파 특성 계산
    %
    % 입력:
    %   data_ff   - Far-Field 데이터 구조체
    %   theta_dir - 관심 방향 theta (rad)
    %   phi_dir   - 관심 방향 phi (rad)
    %
    % 출력:
    %   axial_ratio - 축비 (dB)
    %   tilt_angle  - 틸트 각도 (rad)
    %   sense       - 회전 방향: 'RHCP', 'LHCP', 'Linear'
    
    % 해당 방향의 전계 성분 추출
    [~, idx] = min(abs(data_ff.theta - theta_dir) + abs(data_ff.phi - phi_dir));
    
    E_theta = data_ff.E_theta(idx);
    E_phi = data_ff.E_phi(idx);
    
    % 편파 타원 파라미터 계산
    % Stokes 파라미터
    S0 = abs(E_theta)^2 + abs(E_phi)^2;
    S1 = abs(E_theta)^2 - abs(E_phi)^2;
    S2 = 2 * real(E_theta * conj(E_phi));
    S3 = -2 * imag(E_theta * conj(E_phi));
    
    % 틸트 각도
    tilt_angle = 0.5 * atan2(S2, S1);
    
    % 타원율 각도
    ellipticity_angle = 0.5 * asin(S3 / S0);
    
    % 축비
    axial_ratio_linear = abs(tan(ellipticity_angle));
    if axial_ratio_linear < 1
        axial_ratio_linear = 1 / axial_ratio_linear;
    end
    axial_ratio = 20 * log10(axial_ratio_linear);
    
    % 회전 방향
    if S3 > 0.1 * S0
        sense = 'LHCP';
    elseif S3 < -0.1 * S0
        sense = 'RHCP';
    else
        sense = 'Linear';
    end
    
    fprintf('편파 분석 (theta=%.1f°, phi=%.1f°):\n', theta_dir * 180 / pi, phi_dir * 180 / pi);
    fprintf('  축비: %.2f dB\n', axial_ratio);
    fprintf('  틸트 각도: %.2f°\n', tilt_angle * 180 / pi);
    fprintf('  회전 방향: %s\n', sense);
end

function plotPolarizationEllipse(data_ff, theta_dir, phi_dir)
    % 편파 타원 플롯
    %
    % 입력:
    %   data_ff   - Far-Field 데이터 구조체
    %   theta_dir - 관심 방향 theta (rad)
    %   phi_dir   - 관심 방향 phi (rad)
    
    % 해당 방향의 전계 성분 추출
    [~, idx] = min(abs(data_ff.theta - theta_dir) + abs(data_ff.phi - phi_dir));
    
    E_theta = data_ff.E_theta(idx);
    E_phi = data_ff.E_phi(idx);
    
    % 시간에 따른 전계 벡터 (한 주기)
    t = linspace(0, 2*pi, 360);
    
    % 순시 전계
    E_theta_t = real(E_theta * exp(1j * t));
    E_phi_t = real(E_phi * exp(1j * t));
    
    % 정규화
    max_E = max(sqrt(E_theta_t.^2 + E_phi_t.^2));
    E_theta_t = E_theta_t / max_E;
    E_phi_t = E_phi_t / max_E;
    
    % 플롯
    figure;
    
    % 편파 타원
    plot(E_theta_t, E_phi_t, 'b-', 'LineWidth', 2);
    hold on;
    
    % 시작점 표시
    plot(E_theta_t(1), E_phi_t(1), 'go', 'MarkerSize', 10, 'MarkerFaceColor', 'g');
    
    % 회전 방향 화살표
    arrow_idx = 45;
    quiver(E_theta_t(arrow_idx), E_phi_t(arrow_idx), ...
           E_theta_t(arrow_idx + 5) - E_theta_t(arrow_idx), ...
           E_phi_t(arrow_idx + 5) - E_phi_t(arrow_idx), ...
           0.5, 'r', 'LineWidth', 2, 'MaxHeadSize', 2);
    
    hold off;
    
    axis equal;
    grid on;
    xlabel('E_\theta (normalized)');
    ylabel('E_\phi (normalized)');
    title(sprintf('Polarization Ellipse (\\theta=%.1f°, \\phi=%.1f°)', ...
                  theta_dir * 180 / pi, phi_dir * 180 / pi));
    xlim([-1.2, 1.2]);
    ylim([-1.2, 1.2]);
    
    % 편파 특성 계산 및 표시
    [axial_ratio, tilt_angle, sense] = calculatePolarization(data_ff, theta_dir, phi_dir);
    
    text_str = sprintf('AR = %.2f dB\nTilt = %.1f°\nSense: %s', ...
                       axial_ratio, tilt_angle * 180 / pi, sense);
    text(0.7, -0.9, text_str, 'FontSize', 10, 'BackgroundColor', 'white');
end

%% 데이터 내보내기 함수
function exportToNSI(filename, data_ff, params)
    % NSI 형식으로 Far-Field 데이터 내보내기
    %
    % 입력:
    %   filename - 출력 파일 경로
    %   data_ff  - Far-Field 데이터 구조체
    %   params   - 파라미터 구조체
    
    fprintf('NSI 형식으로 내보내기: %s\n', filename);
    
    fid = fopen(filename, 'w');
    
    if fid == -1
        error('파일을 생성할 수 없습니다: %s', filename);
    end
    
    % 헤더
    fprintf(fid, '! NSI Far-Field Data File\n');
    fprintf(fid, '! Generated: %s\n', datestr(now));
    fprintf(fid, '! Frequency: %.6f GHz\n', params.frequency / 1e9);
    fprintf(fid, '!\n');
    fprintf(fid, '! Theta(deg)  Phi(deg)  E_theta_mag(dB)  E_theta_phase(deg)  E_phi_mag(dB)  E_phi_phase(deg)\n');
    
    % 데이터 정규화
    E_total = sqrt(abs(data_ff.E_theta).^2 + abs(data_ff.E_phi).^2);
    E_max = max(E_total);
    
    for i = 1:length(data_ff.theta)
        theta_deg = data_ff.theta(i) * 180 / pi;
        phi_deg = data_ff.phi(i) * 180 / pi;
        
        E_theta_mag_dB = 20 * log10(abs(data_ff.E_theta(i)) / E_max + eps);
        E_theta_phase_deg = angle(data_ff.E_theta(i)) * 180 / pi;
        
        E_phi_mag_dB = 20 * log10(abs(data_ff.E_phi(i)) / E_max + eps);
        E_phi_phase_deg = angle(data_ff.E_phi(i)) * 180 / pi;
        
        fprintf(fid, '%10.4f  %10.4f  %12.4f  %12.4f  %12.4f  %12.4f\n', ...
                theta_deg, phi_deg, E_theta_mag_dB, E_theta_phase_deg, ...
                E_phi_mag_dB, E_phi_phase_deg);
    end
    
    fclose(fid);
    
    fprintf('NSI 형식 내보내기 완료: %d 포인트\n', length(data_ff.theta));
end

function exportToGRASP(filename, data_ff, params)
    % GRASP 형식으로 Far-Field 데이터 내보내기
    %
    % 입력:
    %   filename - 출력 파일 경로
    %   data_ff  - Far-Field 데이터 구조체
    %   params   - 파라미터 구조체
    
    fprintf('GRASP 형식으로 내보내기: %s\n', filename);
    
    fid = fopen(filename, 'w');
    
    if fid == -1
        error('파일을 생성할 수 없습니다: %s', filename);
    end
    
    % 고유 좌표값
    theta_unique = unique(data_ff.theta);
    phi_unique = unique(data_ff.phi);
    
    n_theta = length(theta_unique);
    n_phi = length(phi_unique);
    
    % GRASP 헤더
    fprintf(fid, '++++\n');
    fprintf(fid, 'Field data in spherical grid\n');
    fprintf(fid, 'Frequency: %.6f GHz\n', params.frequency / 1e9);
    fprintf(fid, 'Date: %s\n', datestr(now));
    fprintf(fid, '++++\n');
    fprintf(fid, 'KTYPE = 1\n');
    fprintf(fid, 'NSET = 1\n');
    fprintf(fid, 'ICOMP = 3\n');  % E_theta and E_phi
    fprintf(fid, 'NCOMP = 2\n');
    fprintf(fid, 'IGRID = 1\n');  % Spherical grid
    fprintf(fid, 'IX = %d\n', n_phi);
    fprintf(fid, 'IY = %d\n', n_theta);
    fprintf(fid, 'XS = %.6f\n', min(phi_unique) * 180 / pi);
    fprintf(fid, 'YS = %.6f\n', min(theta_unique) * 180 / pi);
    fprintf(fid, 'XE = %.6f\n', max(phi_unique) * 180 / pi);
    fprintf(fid, 'YE = %.6f\n', max(theta_unique) * 180 / pi);
    fprintf(fid, '++++\n');
    
    % 데이터 재구성
    E_theta_2d = reshape(data_ff.E_theta, n_theta, n_phi);
    E_phi_2d = reshape(data_ff.E_phi, n_theta, n_phi);
    
    % 데이터 출력
    for j = 1:n_phi
        for i = 1:n_theta
            fprintf(fid, '%.8e %.8e %.8e %.8e\n', ...
                    real(E_theta_2d(i, j)), imag(E_theta_2d(i, j)), ...
                    real(E_phi_2d(i, j)), imag(E_phi_2d(i, j)));
        end
    end
    
    fclose(fid);
    
    fprintf('GRASP 형식 내보내기 완료\n');
end

function exportToHFSS(filename, data_ff, params)
    % HFSS 형식으로 Far-Field 데이터 내보내기
    %
    % 입력:
    %   filename - 출력 파일 경로
    %   data_ff  - Far-Field 데이터 구조체
    %   params   - 파라미터 구조체
    
    fprintf('HFSS 형식으로 내보내기: %s\n', filename);
    
    fid = fopen(filename, 'w');
    
    if fid == -1
        error('파일을 생성할 수 없습니다: %s', filename);
    end
    
    % HFSS 헤더
    fprintf(fid, '$begin ''FarFieldData''\n');
    fprintf(fid, '  Frequency=%.6fGHz\n', params.frequency / 1e9);
    fprintf(fid, '  CoordinateSystem=''Spherical''\n');
    fprintf(fid, '  $begin ''ThetaPhiPoints''\n');
    
    % 정규화
    E_total = sqrt(abs(data_ff.E_theta).^2 + abs(data_ff.E_phi).^2);
    E_max = max(E_total);
    
    for i = 1:length(data_ff.theta)
        theta_deg = data_ff.theta(i) * 180 / pi;
        phi_deg = data_ff.phi(i) * 180 / pi;
        
        % dB 및 위상
        E_theta_dB = 20 * log10(abs(data_ff.E_theta(i)) / E_max + eps);
        E_theta_phase = angle(data_ff.E_theta(i)) * 180 / pi;
        E_phi_dB = 20 * log10(abs(data_ff.E_phi(i)) / E_max + eps);
        E_phi_phase = angle(data_ff.E_phi(i)) * 180 / pi;
        
        fprintf(fid, '    Theta=%.4f Phi=%.4f rETheta=(%.6f,%.4f) rEPhi=(%.6f,%.4f)\n', ...
                theta_deg, phi_deg, E_theta_dB, E_theta_phase, E_phi_dB, E_phi_phase);
    end
    
    fprintf(fid, '  $end ''ThetaPhiPoints''\n');
    fprintf(fid, '$end ''FarFieldData''\n');
    
    fclose(fid);
    
    fprintf('HFSS 형식 내보내기 완료\n');
end

function exportToCST(filename, data_ff, params)
    % CST 형식으로 Far-Field 데이터 내보내기
    %
    % 입력:
    %   filename - 출력 파일 경로
    %   data_ff  - Far-Field 데이터 구조체
    %   params   - 파라미터 구조체
    
    fprintf('CST 형식으로 내보내기: %s\n', filename);
    
    fid = fopen(filename, 'w');
    
    if fid == -1
        error('파일을 생성할 수 없습니다: %s', filename);
    end
    
    % CST 헤더
    fprintf(fid, '// CST Farfield Source File\n');
    fprintf(fid, '// Generated: %s\n', datestr(now));
    fprintf(fid, '// Frequency: %.6f GHz\n', params.frequency / 1e9);
    fprintf(fid, '//\n');
    fprintf(fid, '// Theta [deg.]  Phi [deg.]  Abs(Theta)[dBV/m]  Phase(Theta)[deg.]  Abs(Phi)[dBV/m]  Phase(Phi)[deg.]  Ax.Ratio[dB]\n');
    
    % 정규화
    E_total = sqrt(abs(data_ff.E_theta).^2 + abs(data_ff.E_phi).^2);
    E_max = max(E_total);
    
    for i = 1:length(data_ff.theta)
        theta_deg = data_ff.theta(i) * 180 / pi;
        phi_deg = data_ff.phi(i) * 180 / pi;
        
        E_theta_dB = 20 * log10(abs(data_ff.E_theta(i)) / E_max + eps);
        E_theta_phase = angle(data_ff.E_theta(i)) * 180 / pi;
        E_phi_dB = 20 * log10(abs(data_ff.E_phi(i)) / E_max + eps);
        E_phi_phase = angle(data_ff.E_phi(i)) * 180 / pi;
        
        % 축비 계산
        E_theta_abs = abs(data_ff.E_theta(i));
        E_phi_abs = abs(data_ff.E_phi(i));
        if E_phi_abs > eps
            AR = 20 * log10(E_theta_abs / E_phi_abs);
        else
            AR = 100;  % 선형 편파
        end
        
        fprintf(fid, '%.4f  %.4f  %.6f  %.4f  %.6f  %.4f  %.4f\n', ...
                theta_deg, phi_deg, E_theta_dB, E_theta_phase, ...
                E_phi_dB, E_phi_phase, AR);
    end
    
    fclose(fid);
    
    fprintf('CST 형식 내보내기 완료\n');
end

%% 배치 처리 함수
function batch_results = processBatchNF2FF(file_list, params, output_dir)
    % 다수의 Near-Field 데이터 파일 배치 처리
    %
    % 입력:
    %   file_list  - 입력 파일 경로 셀 배열
    %   params     - 공통 파라미터 구조체
    %   output_dir - 출력 디렉토리
    %
    % 출력:
    %   batch_results - 결과 구조체 배열
    
    fprintf('========================================\n');
    fprintf('배치 NF2FF 처리 시작\n');
    fprintf('파일 수: %d\n', length(file_list));
    fprintf('========================================\n\n');
    
    % 출력 디렉토리 생성
    if ~exist(output_dir, 'dir')
        mkdir(output_dir);
    end
    
    n_files = length(file_list);
    batch_results = struct([]);
    
    for i = 1:n_files
        fprintf('\n[%d/%d] 처리 중: %s\n', i, n_files, file_list{i});
        
        try
            % 데이터 로드
            data_nf = loadNFData(file_list{i});
            
            % 유효성 검사
            validateNFData(data_nf, 'cylindrical');
            
            % NF2FF 변환
            data_ff = cylindricalNF2FF(data_nf, params);
            
            % 결과 분석
            result.filename = file_list{i};
            result.directivity = calculateDirectivity(data_ff);
            [result.hpbw_E, ~] = calculateBeamwidth(data_ff, 0);
            [result.hpbw_H, ~] = calculateBeamwidth(data_ff, pi/2);
            [result.sll_E, ~] = calculateSidelobeLevel(data_ff, 0);
            [result.sll_H, ~] = calculateSidelobeLevel(data_ff, pi/2);
            result.success = true;
            result.error_msg = '';
            
            % 결과 저장
            [~, name, ~] = fileparts(file_list{i});
            
            % Far-Field 데이터 저장
            ff_filename = fullfile(output_dir, [name, '_ff.mat']);
            save(ff_filename, 'data_ff', 'params');
            
            % CSV 저장
            csv_filename = fullfile(output_dir, [name, '_ff.csv']);
            saveFFDataToCSV(csv_filename, data_ff);
            
            % 플롯 저장
            fig = figure('Visible', 'off');
            plotPattern2D(data_ff, 0, 'rectangular');
            title(sprintf('%s - E-plane', name), 'Interpreter', 'none');
            saveas(fig, fullfile(output_dir, [name, '_E_plane.png']));
            close(fig);
            
            fig = figure('Visible', 'off');
            plotPattern2D(data_ff, pi/2, 'rectangular');
            title(sprintf('%s - H-plane', name), 'Interpreter', 'none');
            saveas(fig, fullfile(output_dir, [name, '_H_plane.png']));
            close(fig);
            
            result.output_files = {ff_filename, csv_filename};
            
            fprintf('  처리 완료\n');
            fprintf('  지향성: %.2f dBi\n', result.directivity);
            
        catch ME
            result.filename = file_list{i};
            result.success = false;
            result.error_msg = ME.message;
            result.directivity = NaN;
            result.hpbw_E = NaN;
            result.hpbw_H = NaN;
            result.sll_E = NaN;
            result.sll_H = NaN;
            result.output_files = {};
            
            fprintf('  오류 발생: %s\n', ME.message);
        end
        
        batch_results = [batch_results, result];
    end
    
    % 요약 보고서 생성
    generateBatchReport(batch_results, fullfile(output_dir, 'batch_summary.txt'));
    
    fprintf('\n========================================\n');
    fprintf('배치 처리 완료\n');
    fprintf('성공: %d, 실패: %d\n', sum([batch_results.success]), sum(~[batch_results.success]));
    fprintf('========================================\n');
end

function generateBatchReport(batch_results, output_file)
    % 배치 처리 요약 보고서 생성
    %
    % 입력:
    %   batch_results - 배치 결과 구조체 배열
    %   output_file   - 출력 파일 경로
    
    fid = fopen(output_file, 'w');
    
    if fid == -1
        warning('요약 보고서를 생성할 수 없습니다.');
        return;
    end
    
    fprintf(fid, '================================================================================\n');
    fprintf(fid, '                        BATCH NF2FF PROCESSING SUMMARY\n');
    fprintf(fid, '================================================================================\n\n');
    fprintf(fid, 'Generated: %s\n', datestr(now));
    fprintf(fid, 'Total Files: %d\n', length(batch_results));
    fprintf(fid, 'Successful: %d\n', sum([batch_results.success]));
    fprintf(fid, 'Failed: %d\n\n', sum(~[batch_results.success]));
    
    % 성공한 결과 테이블
    fprintf(fid, '--------------------------------------------------------------------------------\n');
    fprintf(fid, '                              SUCCESSFUL RESULTS\n');
    fprintf(fid, '--------------------------------------------------------------------------------\n');
    fprintf(fid, '%-40s %10s %10s %10s %10s %10s\n', ...
            'Filename', 'Dir(dBi)', 'HPBW_E(°)', 'HPBW_H(°)', 'SLL_E(dB)', 'SLL_H(dB)');
    fprintf(fid, '--------------------------------------------------------------------------------\n');
    
    for i = 1:length(batch_results)
        if batch_results(i).success
            [~, name, ext] = fileparts(batch_results(i).filename);
            short_name = [name, ext];
            if length(short_name) > 38
                short_name = [short_name(1:35), '...'];
            end
            
            fprintf(fid, '%-40s %10.2f %10.2f %10.2f %10.2f %10.2f\n', ...
                    short_name, ...
                    batch_results(i).directivity, ...
                    batch_results(i).hpbw_E * 180 / pi, ...
                    batch_results(i).hpbw_H * 180 / pi, ...
                    batch_results(i).sll_E, ...
                    batch_results(i).sll_H);
        end
    end
    
    % 실패한 결과
    if sum(~[batch_results.success]) > 0
        fprintf(fid, '\n--------------------------------------------------------------------------------\n');
        fprintf(fid, '                              FAILED RESULTS\n');
        fprintf(fid, '--------------------------------------------------------------------------------\n');
        
        for i = 1:length(batch_results)
            if ~batch_results(i).success
                [~, name, ext] = fileparts(batch_results(i).filename);
                fprintf(fid, 'File: %s%s\n', name, ext);
                fprintf(fid, '  Error: %s\n\n', batch_results(i).error_msg);
            end
        end
    end
    
    % 통계 요약
    successful_results = batch_results([batch_results.success]);
    
    if ~isempty(successful_results)
        fprintf(fid, '\n--------------------------------------------------------------------------------\n');
        fprintf(fid, '                              STATISTICS\n');
        fprintf(fid, '--------------------------------------------------------------------------------\n');
        
        dir_values = [successful_results.directivity];
        hpbw_E_values = [successful_results.hpbw_E] * 180 / pi;
        hpbw_H_values = [successful_results.hpbw_H] * 180 / pi;
        sll_E_values = [successful_results.sll_E];
        sll_H_values = [successful_results.sll_H];
        
        fprintf(fid, '\n                    %12s %12s %12s %12s\n', 'Mean', 'Std', 'Min', 'Max');
        fprintf(fid, 'Directivity (dBi):  %12.2f %12.2f %12.2f %12.2f\n', mean(dir_values), std(dir_values), min(dir_values), max(dir_values));
        fprintf(fid, 'HPBW E-plane (°):   %12.2f %12.2f %12.2f %12.2f\n', mean(hpbw_E_values), std(hpbw_E_values), min(hpbw_E_values), max(hpbw_E_values));
        fprintf(fid, 'HPBW H-plane (°):   %12.2f %12.2f %12.2f %12.2f\n', mean(hpbw_H_values), std(hpbw_H_values), min(hpbw_H_values), max(hpbw_H_values));
        fprintf(fid, 'SLL E-plane (dB):   %12.2f %12.2f %12.2f %12.2f\n', mean(sll_E_values), std(sll_E_values), min(sll_E_values), max(sll_E_values));
        fprintf(fid, 'SLL H-plane (dB):   %12.2f %12.2f %12.2f %12.2f\n', mean(sll_H_values), std(sll_H_values), min(sll_H_values), max(sll_H_values));
    end
    
    fprintf(fid, '\n================================================================================\n');
    fprintf(fid, '                              END OF REPORT\n');
    fprintf(fid, '================================================================================\n');
    
    fclose(fid);
    
    fprintf('배치 요약 보고서 생성 완료: %s\n', output_file);
end

%% 고급 신호 처리 함수
function data_nf_filtered = applyDigitalFilter(data_nf, filter_type, params)
    % 디지털 필터 적용
    %
    % 입력:
    %   data_nf     - Near-Field 데이터 구조체
    %   filter_type - 필터 유형: 'lowpass', 'median', 'savgol', 'gaussian'
    %   params      - 필터 파라미터
    %
    % 출력:
    %   data_nf_filtered - 필터링된 Near-Field 데이터
    
    fprintf('디지털 필터 적용: %s\n', filter_type);
    
    data_nf_filtered = data_nf;
    
    % 고유 좌표값 추출
    phi_unique = unique(data_nf.phi);
    z_unique = unique(data_nf.z);
    
    n_phi = length(phi_unique);
    n_z = length(z_unique);
    
    % 2D 배열로 재구성
    E_mag = reshape(data_nf.E(:, 1), n_z, n_phi);
    E_phase = reshape(data_nf.E(:, 2), n_z, n_phi);
    
    if size(data_nf.E, 2) >= 4
        E_mag_2 = reshape(data_nf.E(:, 3), n_z, n_phi);
        E_phase_2 = reshape(data_nf.E(:, 4), n_z, n_phi);
    end
    
    switch lower(filter_type)
        case 'lowpass'
            % 2D 저역통과 필터
            if isfield(params, 'cutoff')
                cutoff = params.cutoff;
            else
                cutoff = 0.5;  % 정규화된 컷오프 주파수
            end
            
            % 간단한 평균 필터 (이동 평균)
            kernel_size = round(1 / cutoff);
            if mod(kernel_size, 2) == 0
                kernel_size = kernel_size + 1;
            end
            kernel = ones(kernel_size) / kernel_size^2;
            
            E_mag = conv2(E_mag, kernel, 'same');
            
            if exist('E_mag_2', 'var')
                E_mag_2 = conv2(E_mag_2, kernel, 'same');
            end
            
        case 'median'
            % 중앙값 필터
            if isfield(params, 'kernel_size')
                kernel_size = params.kernel_size;
            else
                kernel_size = 3;
            end
            
            E_mag = medfilt2(E_mag, [kernel_size, kernel_size]);
            
            if exist('E_mag_2', 'var')
                E_mag_2 = medfilt2(E_mag_2, [kernel_size, kernel_size]);
            end
            
        case 'savgol'
            % Savitzky-Golay 필터
            if isfield(params, 'order')
                order = params.order;
            else
                order = 3;
            end
            
            if isfield(params, 'framelen')
                framelen = params.framelen;
            else
                framelen = 11;
            end
            
            % 각 행과 열에 1D 필터 적용
            for i = 1:n_z
                E_mag(i, :) = sgolayfilt(E_mag(i, :), order, framelen);
            end
            for j = 1:n_phi
                E_mag(:, j) = sgolayfilt(E_mag(:, j), order, framelen);
            end
            
            if exist('E_mag_2', 'var')
                for i = 1:n_z
                    E_mag_2(i, :) = sgolayfilt(E_mag_2(i, :), order, framelen);
                end
                for j = 1:n_phi
                    E_mag_2(:, j) = sgolayfilt(E_mag_2(:, j), order, framelen);
                end
            end
            
        case 'gaussian'
            % 가우시안 필터
            if isfield(params, 'sigma')
                sigma = params.sigma;
            else
                sigma = 1;
            end
            
            E_mag = imgaussfilt(E_mag, sigma);
            
            if exist('E_mag_2', 'var')
                E_mag_2 = imgaussfilt(E_mag_2, sigma);
            end
            
        otherwise
            warning('알 수 없는 필터 유형: %s', filter_type);
            return;
    end
    
    % 결과 저장
    data_nf_filtered.E(:, 1) = E_mag(:);
    data_nf_filtered.E(:, 2) = E_phase(:);
    
    if exist('E_mag_2', 'var')
        data_nf_filtered.E(:, 3) = E_mag_2(:);
        data_nf_filtered.E(:, 4) = E_phase_2(:);
    end
    
    fprintf('필터 적용 완료\n');
end

function data_nf_interp = interpolateNFData(data_nf, new_phi_points, new_z_points)
    % Near-Field 데이터 보간
    %
    % 입력:
    %   data_nf       - 원본 Near-Field 데이터
    %   new_phi_points - 새 phi 포인트 수
    %   new_z_points   - 새 z 포인트 수
    %
    % 출력:
    %   data_nf_interp - 보간된 Near-Field 데이터
    
    fprintf('Near-Field 데이터 보간 중...\n');
    fprintf('  원본: phi=%d, z=%d\n', length(unique(data_nf.phi)), length(unique(data_nf.z)));
    fprintf('  목표: phi=%d, z=%d\n', new_phi_points, new_z_points);
    
    % 원본 그리드
    phi_unique = unique(data_nf.phi);
    z_unique = unique(data_nf.z);
    
    n_phi = length(phi_unique);
    n_z = length(z_unique);
    
    % 2D 배열로 재구성
    E_mag = reshape(data_nf.E(:, 1), n_z, n_phi);
    E_phase = reshape(data_nf.E(:, 2), n_z, n_phi);
    
    % 새 그리드
    new_phi = linspace(min(phi_unique), max(phi_unique), new_phi_points);
    new_z = linspace(min(z_unique), max(z_unique), new_z_points);
    
    [PHI_old, Z_old] = meshgrid(phi_unique, z_unique);
    [PHI_new, Z_new] = meshgrid(new_phi, new_z);
    
    % 보간
    E_mag_interp = interp2(PHI_old, Z_old, E_mag, PHI_new, Z_new, 'spline');
    E_phase_interp = interp2(PHI_old, Z_old, E_phase, PHI_new, Z_new, 'spline');
    
    % 결과 구조체 생성
    data_nf_interp.phi = PHI_new(:);
    data_nf_interp.z = Z_new(:);
    data_nf_interp.r = data_nf.r(1) * ones(new_phi_points * new_z_points, 1);
    data_nf_interp.E = zeros(new_phi_points * new_z_points, size(data_nf.E, 2));
    data_nf_interp.E(:, 1) = E_mag_interp(:);
    data_nf_interp.E(:, 2) = E_phase_interp(:);
    
    % 추가 성분 보간
    if size(data_nf.E, 2) >= 4
        E_mag_2 = reshape(data_nf.E(:, 3), n_z, n_phi);
        E_phase_2 = reshape(data_nf.E(:, 4), n_z, n_phi);
        
        E_mag_2_interp = interp2(PHI_old, Z_old, E_mag_2, PHI_new, Z_new, 'spline');
        E_phase_2_interp = interp2(PHI_old, Z_old, E_phase_2, PHI_new, Z_new, 'spline');
        
        data_nf_interp.E(:, 3) = E_mag_2_interp(:);
        data_nf_interp.E(:, 4) = E_phase_2_interp(:);
    end
    
    % 메타데이터 복사
    if isfield(data_nf, 'frequency')
        data_nf_interp.frequency = data_nf.frequency;
    end
    if isfield(data_nf, 'scan_type')
        data_nf_interp.scan_type = data_nf.scan_type;
    end
    if isfield(data_nf, 'scan_radius')
        data_nf_interp.scan_radius = data_nf.scan_radius;
    end
    
    fprintf('보간 완료: %d 포인트\n', length(data_nf_interp.phi));
end

function [data_nf_corrected, drift_info] = correctPhaseDrift(data_nf, reference_idx)
    % 위상 드리프트 보정
    %
    % 입력:
    %   data_nf      - Near-Field 데이터 구조체
    %   reference_idx - 참조점 인덱스 (선택적)
    %
    % 출력:
    %   data_nf_corrected - 보정된 Near-Field 데이터
    %   drift_info        - 드리프트 정보 구조체
    
    fprintf('위상 드리프트 보정 중...\n');
    
    data_nf_corrected = data_nf;
    n_points = size(data_nf.E, 1);
    
    if nargin < 2 || isempty(reference_idx)
        % 중심점을 참조로 사용
        reference_idx = round(n_points / 2);
    end
    
    % 위상 데이터 추출
    phase_data = data_nf.E(:, 2);
    
    % 드리프트 추정 (선형 추세)
    x = (1:n_points)';
    
    % 위상 언래핑
    phase_unwrapped = unwrap(phase_data);
    
    % 선형 회귀로 드리프트 추정
    p = polyfit(x, phase_unwrapped, 1);
    drift_slope = p(1);
    drift_offset = p(2);
    
    % 드리프트 보정
    drift_correction = drift_slope * x + drift_offset;
    reference_phase = phase_unwrapped(reference_idx);
    
    phase_corrected = phase_unwrapped - drift_correction + reference_phase;
    
    % -pi ~ pi 범위로 래핑
    phase_corrected = mod(phase_corrected + pi, 2*pi) - pi;
    
    data_nf_corrected.E(:, 2) = phase_corrected;
    
    % 두 번째 성분이 있으면 동일하게 보정
    if size(data_nf.E, 2) >= 4
        phase_data_2 = data_nf.E(:, 4);
        phase_unwrapped_2 = unwrap(phase_data_2);
        
        p2 = polyfit(x, phase_unwrapped_2, 1);
        drift_correction_2 = p2(1) * x + p2(2);
        reference_phase_2 = phase_unwrapped_2(reference_idx);
        
        phase_corrected_2 = phase_unwrapped_2 - drift_correction_2 + reference_phase_2;
        phase_corrected_2 = mod(phase_corrected_2 + pi, 2*pi) - pi;
        
        data_nf_corrected.E(:, 4) = phase_corrected_2;
        
        drift_info.slope_2 = p2(1);
    end
    
    % 드리프트 정보 저장
    drift_info.slope = drift_slope;
    drift_info.total_drift = drift_slope * n_points;
    drift_info.reference_idx = reference_idx;
    
    fprintf('  드리프트 기울기: %.6f rad/sample\n', drift_slope);
    fprintf('  총 드리프트: %.2f rad (%.2f°)\n', drift_info.total_drift, drift_info.total_drift * 180 / pi);
    fprintf('위상 드리프트 보정 완료\n');
end

function [data_nf_corrected, amplitude_drift] = correctAmplitudeDrift(data_nf, method)
    % 진폭 드리프트 보정
    %
    % 입력:
    %   data_nf - Near-Field 데이터 구조체
    %   method  - 보정 방법: 'linear', 'polynomial', 'spline'
    %
    % 출력:
    %   data_nf_corrected - 보정된 Near-Field 데이터
    %   amplitude_drift   - 드리프트 정보
    
    if nargin < 2
        method = 'linear';
    end
    
    fprintf('진폭 드리프트 보정 중 (방법: %s)...\n', method);
    
    data_nf_corrected = data_nf;
    n_points = size(data_nf.E, 1);
    
    % 진폭 데이터 추출
    amplitude_data = data_nf.E(:, 1);
    
    x = (1:n_points)';
    
    switch lower(method)
        case 'linear'
            % 선형 드리프트 보정
            p = polyfit(x, amplitude_data, 1);
            trend = polyval(p, x);
            
        case 'polynomial'
            % 다항식 드리프트 보정
            p = polyfit(x, amplitude_data, 3);
            trend = polyval(p, x);
            
        case 'spline'
            % 스플라인 기반 저주파 트렌드 추출
            n_knots = 10;
            knot_idx = round(linspace(1, n_points, n_knots));
            knot_values = amplitude_data(knot_idx);
            trend = interp1(knot_idx, knot_values, x, 'spline');
            
        otherwise
            warning('알 수 없는 보정 방법: %s', method);
            amplitude_drift = [];
            return;
    end
    
    % 평균 레벨 유지하면서 드리프트 제거
    mean_amplitude = mean(amplitude_data);
    amplitude_corrected = amplitude_data - trend + mean_amplitude;
    
    % 음수 방지
    amplitude_corrected(amplitude_corrected < 0) = 0;
    
    data_nf_corrected.E(:, 1) = amplitude_corrected;
    
    % 두 번째 성분도 보정
    if size(data_nf.E, 2) >= 4
        amplitude_data_2 = data_nf.E(:, 3);
        
        switch lower(method)
            case 'linear'
                p2 = polyfit(x, amplitude_data_2, 1);
                trend_2 = polyval(p2, x);
            case 'polynomial'
                p2 = polyfit(x, amplitude_data_2, 3);
                trend_2 = polyval(p2, x);
            case 'spline'
                knot_values_2 = amplitude_data_2(knot_idx);
                trend_2 = interp1(knot_idx, knot_values_2, x, 'spline');
        end
        
        mean_amplitude_2 = mean(amplitude_data_2);
        amplitude_corrected_2 = amplitude_data_2 - trend_2 + mean_amplitude_2;
        amplitude_corrected_2(amplitude_corrected_2 < 0) = 0;
        
        data_nf_corrected.E(:, 3) = amplitude_corrected_2;
    end
    
    % 드리프트 정보
    amplitude_drift.method = method;
    amplitude_drift.trend = trend;
    amplitude_drift.max_drift = max(trend) - min(trend);
    amplitude_drift.drift_percentage = amplitude_drift.max_drift / mean_amplitude * 100;
    
    fprintf('  최대 드리프트: %.4f (%.2f%%)\n', amplitude_drift.max_drift, amplitude_drift.drift_percentage);
    fprintf('진폭 드리프트 보정 완료\n');
end

%% 트렁케이션 오류 분석 함수
function [error_estimate, recommendation] = analyzeTruncationError(data_nf, params)
    % 트렁케이션 오류 분석
    %
    % 입력:
    %   data_nf - Near-Field 데이터 구조체
    %   params  - 파라미터 구조체
    %
    % 출력:
    %   error_estimate  - 오류 추정값
    %   recommendation  - 권장 사항
    
    fprintf('트렁케이션 오류 분석 중...\n');
    
    % 고유 좌표값
    phi_unique = unique(data_nf.phi);
    z_unique = unique(data_nf.z);
    
    n_phi = length(phi_unique);
    n_z = length(z_unique);
    
    % 2D 배열로 재구성
    E_mag = reshape(data_nf.E(:, 1), n_z, n_phi);
    
    % 에지 레벨 분석
    % 상단 에지
    edge_top = mean(E_mag(end, :));
    % 하단 에지
    edge_bottom = mean(E_mag(1, :));
    % 중심 레벨
    center_level = max(E_mag(:));
    
    % 에지 레벨 (dB)
    edge_level_top_dB = 20 * log10(edge_top / center_level + eps);
    edge_level_bottom_dB = 20 * log10(edge_bottom / center_level + eps);
    
    % 에지 테이퍼 계산 (phi 방향은 주기적이므로 z 방향만)
    edge_taper_dB = max(edge_level_top_dB, edge_level_bottom_dB);
    
    % 오류 추정 (경험적 공식)
    % 에지 레벨이 -30dB 이하면 트렁케이션 오류 무시 가능
    if edge_taper_dB < -40
        error_estimate.truncation_error_dB = 0.01;
        error_estimate.severity = 'negligible';
    elseif edge_taper_dB < -30
        error_estimate.truncation_error_dB = 0.05;
        error_estimate.severity = 'low';
    elseif edge_taper_dB < -20
        error_estimate.truncation_error_dB = 0.2;
        error_estimate.severity = 'moderate';
    elseif edge_taper_dB < -10
        error_estimate.truncation_error_dB = 0.5;
        error_estimate.severity = 'high';
    else
        error_estimate.truncation_error_dB = 1.0;
        error_estimate.severity = 'critical';
    end
    
    error_estimate.edge_level_top_dB = edge_level_top_dB;
    error_estimate.edge_level_bottom_dB = edge_level_bottom_dB;
    error_estimate.edge_taper_dB = edge_taper_dB;
    
    % 권장 사항
    recommendation = struct();
    
    if edge_taper_dB > -20
        % 스캔 범위 확장 권장
        z_range = max(z_unique) - min(z_unique);
        required_extension = z_range * 0.2;  % 20% 확장 권장
        
        recommendation.action = 'extend_scan_range';
        recommendation.message = sprintf('스캔 범위를 %.1f mm 확장하는 것을 권장합니다.', required_extension * 1000);
        recommendation.new_z_range = [min(z_unique) - required_extension/2, max(z_unique) + required_extension/2];
    else
        recommendation.action = 'none';
        recommendation.message = '현재 스캔 범위가 적절합니다.';
    end
    
    % 결과 출력
    fprintf('  에지 레벨 (상단): %.2f dB\n', edge_level_top_dB);
    fprintf('  에지 레벨 (하단): %.2f dB\n', edge_level_bottom_dB);
    fprintf('  추정 트렁케이션 오류: %.2f dB (%s)\n', error_estimate.truncation_error_dB, error_estimate.severity);
    fprintf('  권장 사항: %s\n', recommendation.message);
end

function data_nf_windowed = applyWindowFunction(data_nf, window_type, params)
    % 윈도우 함수 적용 (트렁케이션 효과 완화)
    %
    % 입력:
    %   data_nf     - Near-Field 데이터 구조체
    %   window_type - 윈도우 유형: 'tukey', 'cosine', 'gaussian', 'kaiser'
    %   params      - 윈도우 파라미터
    %
    % 출력:
    %   data_nf_windowed - 윈도우 적용된 데이터
    
    if nargin < 2
        window_type = 'tukey';
    end
    if nargin < 3
        params = struct();
    end
    
    fprintf('윈도우 함수 적용: %s\n', window_type);
    
    data_nf_windowed = data_nf;
    
    % 고유 좌표값
    phi_unique = unique(data_nf.phi);
    z_unique = unique(data_nf.z);
    
    n_phi = length(phi_unique);
    n_z = length(z_unique);
    
    % 1D 윈도우 생성 (z 방향)
    switch lower(window_type)
        case 'tukey'
            if isfield(params, 'alpha')
                alpha = params.alpha;
            else
                alpha = 0.25;  % 기본값: 25% 테이퍼
            end
            w_z = tukeywin(n_z, alpha);
            
        case 'cosine'
            w_z = sin(pi * (0:n_z-1)' / (n_z - 1));
            
        case 'gaussian'
            if isfield(params, 'sigma')
                sigma = params.sigma;
            else
                sigma = 0.4;
            end
            n = (0:n_z-1)' - (n_z - 1) / 2;
            w_z = exp(-0.5 * (n / (sigma * n_z / 2)).^2);
            
        case 'kaiser'
            if isfield(params, 'beta')
                beta = params.beta;
            else
                beta = 5;
            end
            w_z = kaiser(n_z, beta);
            
        case 'hamming'
            w_z = hamming(n_z);
            
        case 'hann'
            w_z = hann(n_z);
            
        case 'blackman'
            w_z = blackman(n_z);
            
        otherwise
            warning('알 수 없는 윈도우 유형: %s. Tukey 윈도우를 사용합니다.', window_type);
            w_z = tukeywin(n_z, 0.25);
    end
    
    % phi 방향은 주기적이므로 윈도우 적용하지 않음 (또는 옵션으로)
    w_phi = ones(n_phi, 1);
    
    % 2D 윈도우 생성
    [W_PHI, W_Z] = meshgrid(w_phi, w_z);
    W_2D = W_PHI .* W_Z;
    
    % 2D 배열로 재구성
    E_mag = reshape(data_nf.E(:, 1), n_z, n_phi);
    E_phase = reshape(data_nf.E(:, 2), n_z, n_phi);
    
    % 복소수 전계에 윈도우 적용
    E_complex = E_mag .* exp(1j * E_phase);
    E_complex_windowed = E_complex .* W_2D;
    
    E_mag_windowed = abs(E_complex_windowed);
    E_phase_windowed = angle(E_complex_windowed);
    
    data_nf_windowed.E(:, 1) = E_mag_windowed(:);
    data_nf_windowed.E(:, 2) = E_phase_windowed(:);
    
    % 두 번째 성분도 처리
    if size(data_nf.E, 2) >= 4
        E_mag_2 = reshape(data_nf.E(:, 3), n_z, n_phi);
        E_phase_2 = reshape(data_nf.E(:, 4), n_z, n_phi);
        
        E_complex_2 = E_mag_2 .* exp(1j * E_phase_2);
        E_complex_2_windowed = E_complex_2 .* W_2D;
        
        data_nf_windowed.E(:, 3) = abs(E_complex_2_windowed(:));
        data_nf_windowed.E(:, 4) = angle(E_complex_2_windowed(:));
    end
    
    fprintf('윈도우 함수 적용 완료\n');
end

%% 다중 주파수 처리 함수
function data_ff_multi = processMultiFrequency(data_nf_multi, params)
    % 다중 주파수 Near-Field 데이터 처리
    %
    % 입력:
    %   data_nf_multi - 다중 주파수 Near-Field 데이터 셀 배열
    %   params        - 파라미터 구조체
    %
    % 출력:
    %   data_ff_multi - 다중 주파수 Far-Field 결과 구조체
    
    fprintf('다중 주파수 NF2FF 처리 시작\n');
    
    n_freq = length(data_nf_multi);
    fprintf('주파수 포인트 수: %d\n', n_freq);
    
    data_ff_multi = struct();
    data_ff_multi.frequency = zeros(n_freq, 1);
    data_ff_multi.directivity = zeros(n_freq, 1);
    data_ff_multi.hpbw_E = zeros(n_freq, 1);
    data_ff_multi.hpbw_H = zeros(n_freq, 1);
    data_ff_multi.data_ff = cell(n_freq, 1);
    
    for i = 1:n_freq
        fprintf('\n[%d/%d] 주파수: %.3f GHz\n', i, n_freq, data_nf_multi{i}.frequency / 1e9);
        
        % 개별 주파수 파라미터 설정
        params_i = params;
        params_i.frequency = data_nf_multi{i}.frequency;
        
        % NF2FF 변환
        data_ff = cylindricalNF2FF(data_nf_multi{i}, params_i);
        
        % 결과 저장
        data_ff_multi.frequency(i) = data_nf_multi{i}.frequency;
        data_ff_multi.directivity(i) = calculateDirectivity(data_ff);
        [data_ff_multi.hpbw_E(i), ~] = calculateBeamwidth(data_ff, 0);
        [data_ff_multi.hpbw_H(i), ~] = calculateBeamwidth(data_ff, pi/2);
        data_ff_multi.data_ff{i} = data_ff;
        
        fprintf('  지향성: %.2f dBi\n', data_ff_multi.directivity(i));
        fprintf('  HPBW (E-plane): %.2f°\n', data_ff_multi.hpbw_E(i) * 180 / pi);
    end
    
    fprintf('\n다중 주파수 처리 완료\n');
end

function plotMultiFrequencyResults(data_ff_multi)
    % 다중 주파수 결과 플롯
    %
    % 입력:
    %   data_ff_multi - 다중 주파수 Far-Field 결과 구조체
    
    freq_GHz = data_ff_multi.frequency / 1e9;
    
    figure('Position', [100, 100, 1200, 800]);
    
    % 지향성 vs 주파수
    subplot(2, 2, 1);
    plot(freq_GHz, data_ff_multi.directivity, 'b-o', 'LineWidth', 2, 'MarkerSize', 8);
    xlabel('Frequency (GHz)');
    ylabel('Directivity (dBi)');
    title('Directivity vs Frequency');
    grid on;
    
    % HPBW vs 주파수
    subplot(2, 2, 2);
    plot(freq_GHz, data_ff_multi.hpbw_E * 180 / pi, 'b-o', 'LineWidth', 2, 'MarkerSize', 8);
    hold on;
    plot(freq_GHz, data_ff_multi.hpbw_H * 180 / pi, 'r-s', 'LineWidth', 2, 'MarkerSize', 8);
    hold off;
    xlabel('Frequency (GHz)');
    ylabel('HPBW (degrees)');
    title('Half-Power Beamwidth vs Frequency');
    legend('E-plane', 'H-plane', 'Location', 'best');
    grid on;
    
    % 선택된 주파수의 패턴 비교 (E-plane)
    subplot(2, 2, 3);
    n_freq = length(data_ff_multi.frequency);
    colors = jet(n_freq);
    
    hold on;
    for i = 1:n_freq
        data_ff = data_ff_multi.data_ff{i};
        
        % E-plane 추출 (phi = 0)
        phi_target = 0;
        tol = 0.01;
        idx = abs(data_ff.phi - phi_target) < tol;
        
        theta_cut = data_ff.theta(idx);
        E_theta_cut = data_ff.E_theta(idx);
        E_phi_cut = data_ff.E_phi(idx);
        
        E_total = sqrt(abs(E_theta_cut).^2 + abs(E_phi_cut).^2);
        E_total_dB = 20 * log10(E_total / max(E_total) + eps);
        
        plot(theta_cut * 180 / pi, E_total_dB, 'Color', colors(i, :), 'LineWidth', 1.5);
    end
    hold off;
    
    xlabel('Theta (degrees)');
    ylabel('Normalized Pattern (dB)');
    title('E-plane Pattern vs Frequency');
    xlim([0, 180]);
    ylim([-40, 0]);
    grid on;
    
    % 컬러바 추가
    colormap(gca, jet);
    c = colorbar;
    c.Label.String = 'Frequency (GHz)';
    caxis([min(freq_GHz), max(freq_GHz)]);
    
    % 선택된 주파수의 패턴 비교 (H-plane)
    subplot(2, 2, 4);
    
    hold on;
    for i = 1:n_freq
        data_ff = data_ff_multi.data_ff{i};
        
        % H-plane 추출 (phi = 90°)
        phi_target = pi / 2;
        tol = 0.01;
        idx = abs(data_ff.phi - phi_target) < tol;
        
        theta_cut = data_ff.theta(idx);
        E_theta_cut = data_ff.E_theta(idx);
        E_phi_cut = data_ff.E_phi(idx);
        
        E_total = sqrt(abs(E_theta_cut).^2 + abs(E_phi_cut).^2);
        E_total_dB = 20 * log10(E_total / max(E_total) + eps);
        
        plot(theta_cut * 180 / pi, E_total_dB, 'Color', colors(i, :), 'LineWidth', 1.5);
    end
    hold off;
    
    xlabel('Theta (degrees)');
    ylabel('Normalized Pattern (dB)');
    title('H-plane Pattern vs Frequency');
    xlim([0, 180]);
    ylim([-40, 0]);
    grid on;
    
    colormap(gca, jet);
    c = colorbar;
    c.Label.String = 'Frequency (GHz)';
    caxis([min(freq_GHz), max(freq_GHz)]);
    
    sgtitle('Multi-Frequency Analysis Results');
end

%% 오류 분석 및 불확실성 평가 함수
function uncertainty = estimateUncertainty(data_nf, data_ff, params)
    % 측정 불확실성 추정
    %
    % 입력:
    %   data_nf - Near-Field 데이터 구조체
    %   data_ff - Far-Field 데이터 구조체
    %   params  - 파라미터 구조체
    %
    % 출력:
    %   uncertainty - 불확실성 추정 구조체
    
    fprintf('측정 불확실성 추정 중...\n');
    
    uncertainty = struct();
    
    % 1. 위치 불확실성
    if isfield(params, 'position_accuracy')
        pos_accuracy = params.position_accuracy;  % in meters
    else
        pos_accuracy = 0.1e-3;  % 기본값: 0.1 mm
    end
    
    lambda = 3e8 / params.frequency;
    k = 2 * pi / lambda;
    
    % 위치 오류로 인한 위상 불확실성
    phase_uncertainty_position = k * pos_accuracy;
    
    % 2. 진폭 불확실성
    if isfield(params, 'amplitude_accuracy_dB')
        amplitude_uncertainty_dB = params.amplitude_accuracy_dB;
    else
        amplitude_uncertainty_dB = 0.1;  % 기본값: 0.1 dB
    end
    
    % 3. 위상 불확실성
    if isfield(params, 'phase_accuracy_deg')
        phase_uncertainty_deg = params.phase_accuracy_deg;
    else
        phase_uncertainty_deg = 1;  % 기본값: 1도
    end
    
    phase_uncertainty_measurement = phase_uncertainty_deg * pi / 180;
    
    % 4. 트렁케이션 불확실성
    [truncation_error, ~] = analyzeTruncationError(data_nf, params);
    truncation_uncertainty_dB = truncation_error.truncation_error_dB;
    
    % 5. 프로브 보정 불확실성
    if isfield(params, 'probe_calibration_uncertainty_dB')
        probe_uncertainty_dB = params.probe_calibration_uncertainty_dB;
    else
        probe_uncertainty_dB = 0.2;  % 기본값
    end
    
    % 6. 실내 반사 불확실성
    if isfield(params, 'room_reflection_dB')
        room_reflection_dB = params.room_reflection_dB;
    else
        room_reflection_dB = -40;  % 기본값: -40 dB
    end
    room_reflection_uncertainty_dB = 10^(room_reflection_dB / 20);
    
    % RSS (Root Sum Square) 방법으로 총 불확실성 계산
    % 진폭 불확실성
    amplitude_contributions = [
        amplitude_uncertainty_dB^2,
        truncation_uncertainty_dB^2,
        probe_uncertainty_dB^2,
        (20 * log10(1 + room_reflection_uncertainty_dB))^2
    ];
    
    total_amplitude_uncertainty_dB = sqrt(sum(amplitude_contributions));
    
    % 위상 불확실성
    total_phase_uncertainty_rad = sqrt(phase_uncertainty_position^2 + phase_uncertainty_measurement^2);
    total_phase_uncertainty_deg = total_phase_uncertainty_rad * 180 / pi;
    
    % 지향성 불확실성 추정
    % 경험적 공식: 진폭 불확실성의 약 1.5배
    directivity_uncertainty_dB = 1.5 * total_amplitude_uncertainty_dB;
    
    % 결과 저장
    uncertainty.amplitude_dB = total_amplitude_uncertainty_dB;
    uncertainty.phase_deg = total_phase_uncertainty_deg;
    uncertainty.directivity_dB = directivity_uncertainty_dB;
    
    uncertainty.contributions.position = phase_uncertainty_position * 180 / pi;
    uncertainty.contributions.measurement_amplitude = amplitude_uncertainty_dB;
    uncertainty.contributions.measurement_phase = phase_uncertainty_deg;
    uncertainty.contributions.truncation = truncation_uncertainty_dB;
    uncertainty.contributions.probe = probe_uncertainty_dB;
    uncertainty.contributions.room_reflection = 20 * log10(1 + room_reflection_uncertainty_dB);
    
    % 결과 출력
    fprintf('\n불확실성 추정 결과:\n');
    fprintf('  총 진폭 불확실성: ±%.2f dB\n', total_amplitude_uncertainty_dB);
    fprintf('  총 위상 불확실성: ±%.2f°\n', total_phase_uncertainty_deg);
    fprintf('  지향성 불확실성: ±%.2f dB\n', directivity_uncertainty_dB);
    fprintf('\n불확실성 기여 요소:\n');
    fprintf('  위치 오류: ±%.2f° (위상)\n', uncertainty.contributions.position);
    fprintf('  측정 진폭: ±%.2f dB\n', uncertainty.contributions.measurement_amplitude);
    fprintf('  측정 위상: ±%.2f°\n', uncertainty.contributions.measurement_phase);
    fprintf('  트렁케이션: ±%.2f dB\n', uncertainty.contributions.truncation);
    fprintf('  프로브 보정: ±%.2f dB\n', uncertainty.contributions.probe);
    fprintf('  실내 반사: ±%.2f dB\n', uncertainty.contributions.room_reflection);
end

function plotUncertaintyAnalysis(uncertainty)
    % 불확실성 분석 결과 시각화
    %
    % 입력:
    %   uncertainty - 불확실성 구조체
    
    figure('Position', [100, 100, 1000, 500]);
    
    % 불확실성 기여 요소 막대 그래프
    subplot(1, 2, 1);
    
    categories = {'Position', 'Amp. Meas.', 'Phase Meas.', 'Truncation', 'Probe Cal.', 'Room Refl.'};
    values = [
        uncertainty.contributions.position / 10,  % 스케일 조정
        uncertainty.contributions.measurement_amplitude,
        uncertainty.contributions.measurement_phase / 10,
        uncertainty.contributions.truncation,
        uncertainty.contributions.probe,
        abs(uncertainty.contributions.room_reflection)
    ];
    
    bar(values, 'FaceColor', [0.3, 0.6, 0.9]);
    set(gca, 'XTickLabel', categories, 'XTickLabelRotation', 45);
    ylabel('Uncertainty Contribution (dB or scaled)');
    title('Uncertainty Budget');
    grid on;
    
    % 총 불확실성 파이 차트
    subplot(1, 2, 2);
    
    pie_values = values.^2;  % RSS이므로 제곱
    pie_labels = categories;
    
    pie(pie_values, pie_labels);
    title('Uncertainty Contribution (RSS)');
    
    sgtitle(sprintf('Total Uncertainty: Amplitude ±%.2f dB, Phase ±%.2f°', ...
            uncertainty.amplitude_dB, uncertainty.phase_deg));
end

%% 프로브 보정 함수
function probe_correction = calculateProbeCorrection(probe_pattern, theta, phi)
    % 프로브 패턴 보정 계수 계산
    %
    % 입력:
    %   probe_pattern - 프로브 패턴 데이터 구조체
    %   theta, phi    - Far-Field 각도 (rad)
    %
    % 출력:
    %   probe_correction - 프로브 보정 계수
    
    fprintf('프로브 보정 계수 계산 중...\n');
    
    % 프로브 패턴 보간
    % 프로브 패턴은 theta=0에서 최대라고 가정
    
    if isfield(probe_pattern, 'theta') && isfield(probe_pattern, 'pattern')
        % 실제 프로브 패턴 사용
        probe_response = interp1(probe_pattern.theta, probe_pattern.pattern, theta, 'spline', 0);
    else
        % 이상적인 프로브 가정 (cos 패턴)
        probe_response = cos(theta);
        probe_response(probe_response < 0) = 0;
    end
    
    % 보정 계수 (프로브 패턴의 역수)
    probe_correction = 1 ./ (probe_response + eps);
    
    % 극단적인 값 제한
    max_correction = 100;  % 최대 40 dB 보정
    probe_correction(probe_correction > max_correction) = max_correction;
    
    fprintf('프로브 보정 계수 계산 완료\n');
end

function data_ff_corrected = applyProbeCorrection(data_ff, probe_pattern)
    % Far-Field 데이터에 프로브 보정 적용
    %
    % 입력:
    %   data_ff       - Far-Field 데이터 구조체
    %   probe_pattern - 프로브 패턴 데이터
    %
    % 출력:
    %   data_ff_corrected - 보정된 Far-Field 데이터
    
    fprintf('프로브 보정 적용 중...\n');
    
    data_ff_corrected = data_ff;
    
    % 프로브 보정 계수 계산
    probe_correction = calculateProbeCorrection(probe_pattern, data_ff.theta, data_ff.phi);
    
    % 보정 적용
    data_ff_corrected.E_theta = data_ff.E_theta .* probe_correction;
    data_ff_corrected.E_phi = data_ff.E_phi .* probe_correction;
    
    fprintf('프로브 보정 적용 완료\n');
end

%% 비교 및 검증 함수
function comparison = comparePatterns(data_ff_1, data_ff_2, labels)
    % 두 Far-Field 패턴 비교
    %
    % 입력:
    %   data_ff_1 - 첫 번째 Far-Field 데이터
    %   data_ff_2 - 두 번째 Far-Field 데이터
    %   labels    - 레이블 셀 배열 {'Label1', 'Label2'}
    %
    % 출력:
    %   comparison - 비교 결과 구조체
    
    if nargin < 3
        labels = {'Pattern 1', 'Pattern 2'};
    end
    
    fprintf('패턴 비교 분석 중...\n');
    fprintf('  %s vs %s\n', labels{1}, labels{2});
    
    comparison = struct();
    comparison.labels = labels;
    
    % 지향성 비교
    dir_1 = calculateDirectivity(data_ff_1);
    dir_2 = calculateDirectivity(data_ff_2);
    comparison.directivity_1 = dir_1;
    comparison.directivity_2 = dir_2;
    comparison.directivity_diff = dir_2 - dir_1;
    
    % HPBW 비교
    [hpbw_E_1, ~] = calculateBeamwidth(data_ff_1, 0);
    [hpbw_E_2, ~] = calculateBeamwidth(data_ff_2, 0);
    [hpbw_H_1, ~] = calculateBeamwidth(data_ff_1, pi/2);
    [hpbw_H_2, ~] = calculateBeamwidth(data_ff_2, pi/2);
    
    comparison.hpbw_E_1 = hpbw_E_1 * 180 / pi;
    comparison.hpbw_E_2 = hpbw_E_2 * 180 / pi;
    comparison.hpbw_H_1 = hpbw_H_1 * 180 / pi;
    comparison.hpbw_H_2 = hpbw_H_2 * 180 / pi;
    
    % 상관 계수 계산
    E_total_1 = sqrt(abs(data_ff_1.E_theta).^2 + abs(data_ff_1.E_phi).^2);
    E_total_2 = sqrt(abs(data_ff_2.E_theta).^2 + abs(data_ff_2.E_phi).^2);
    
    % 동일한 그리드 확인 및 보간
    if length(E_total_1) ~= length(E_total_2)
        % 보간 필요
        warning('패턴 크기가 다릅니다. 보간을 수행합니다.');
        E_total_2 = interp1(1:length(E_total_2), E_total_2, ...
                           linspace(1, length(E_total_2), length(E_total_1)), 'spline');
    end
    
    % 정규화
    E_total_1_norm = E_total_1 / max(E_total_1);
    E_total_2_norm = E_total_2(:) / max(E_total_2);
    
    % 상관 계수
    correlation_matrix = corrcoef(E_total_1_norm, E_total_2_norm);
    comparison.correlation = correlation_matrix(1, 2);
    
    % RMS 오차
    comparison.rms_error = sqrt(mean((E_total_1_norm - E_total_2_norm).^2));
    
    % dB 오차
    E_dB_1 = 20 * log10(E_total_1_norm + eps);
    E_dB_2 = 20 * log10(E_total_2_norm + eps);
    
    % 메인 로브 영역에서의 오차 (>-10 dB)
    main_lobe_idx = E_dB_1 > -10;
    comparison.rms_error_main_lobe_dB = sqrt(mean((E_dB_1(main_lobe_idx) - E_dB_2(main_lobe_idx)).^2));
    
    % 결과 출력
    fprintf('\n비교 결과:\n');
    fprintf('  지향성: %s=%.2f dBi, %s=%.2f dBi, 차이=%.2f dB\n', ...
            labels{1}, dir_1, labels{2}, dir_2, comparison.directivity_diff);
    fprintf('  HPBW (E-plane): %s=%.2f°, %s=%.2f°\n', ...
            labels{1}, comparison.hpbw_E_1, labels{2}, comparison.hpbw_E_2);
    fprintf('  HPBW (H-plane): %s=%.2f°, %s=%.2f°\n', ...
            labels{1}, comparison.hpbw_H_1, labels{2}, comparison.hpbw_H_2);
    fprintf('  상관 계수: %.4f\n', comparison.correlation);
    fprintf('  RMS 오차 (선형): %.4f\n', comparison.rms_error);
    fprintf('  RMS 오차 (메인 로브, dB): %.2f dB\n', comparison.rms_error_main_lobe_dB);
end

function plotPatternComparison(data_ff_1, data_ff_2, labels, phi_cut)
    % 두 패턴 비교 플롯
    %
    % 입력:
    %   data_ff_1, data_ff_2 - Far-Field 데이터 구조체
    %   labels               - 레이블 셀 배열
    %   phi_cut              - phi 컷 각도 (rad)
    
    if nargin < 3
        labels = {'Pattern 1', 'Pattern 2'};
    end
    if nargin < 4
        phi_cut = 0;
    end
    
    figure('Position', [100, 100, 1200, 500]);
    
    % 패턴 1 추출
    tol = 0.01;
    idx_1 = abs(data_ff_1.phi - phi_cut) < tol;
    theta_1 = data_ff_1.theta(idx_1);
    E_total_1 = sqrt(abs(data_ff_1.E_theta(idx_1)).^2 + abs(data_ff_1.E_phi(idx_1)).^2);
    E_dB_1 = 20 * log10(E_total_1 / max(E_total_1) + eps);
    
    % 패턴 2 추출
    idx_2 = abs(data_ff_2.phi - phi_cut) < tol;
    theta_2 = data_ff_2.theta(idx_2);
    E_total_2 = sqrt(abs(data_ff_2.E_theta(idx_2)).^2 + abs(data_ff_2.E_phi(idx_2)).^2);
    E_dB_2 = 20 * log10(E_total_2 / max(E_total_2) + eps);
    
    % 직교 좌표 비교
    subplot(1, 3, 1);
    plot(theta_1 * 180 / pi, E_dB_1, 'b-', 'LineWidth', 2);
    hold on;
    plot(theta_2 * 180 / pi, E_dB_2, 'r--', 'LineWidth', 2);
    hold off;
    
    xlabel('Theta (degrees)');
    ylabel('Normalized Pattern (dB)');
    title(sprintf('Pattern Comparison (\\phi = %.1f°)', phi_cut * 180 / pi));
    legend(labels, 'Location', 'best');
    xlim([0, 180]);
    ylim([-40, 0]);
    grid on;
    
    % 극좌표 비교
    subplot(1, 3, 2);
    polarplot(theta_1, E_dB_1 + 40, 'b-', 'LineWidth', 2);
    hold on;
    polarplot(theta_2, E_dB_2 + 40, 'r--', 'LineWidth', 2);
    hold off;
    
    title('Polar Comparison');
    legend(labels, 'Location', 'best');
    rlim([0, 40]);
    
    % 오차 플롯
    subplot(1, 3, 3);
    
    % 보간하여 동일한 theta 그리드에서 비교
    E_dB_2_interp = interp1(theta_2, E_dB_2, theta_1, 'spline', NaN);
    error_dB = E_dB_1 - E_dB_2_interp;
    
    plot(theta_1 * 180 / pi, error_dB, 'k-', 'LineWidth', 2);
    
    xlabel('Theta (degrees)');
    ylabel('Error (dB)');
    title('Pattern Difference');
    xlim([0, 180]);
    grid on;
    
    % 통계 표시
    valid_idx = ~isnan(error_dB);
    rms_error = sqrt(mean(error_dB(valid_idx).^2));
    max_error = max(abs(error_dB(valid_idx)));
    
    text(0.05, 0.95, sprintf('RMS Error: %.2f dB\nMax Error: %.2f dB', rms_error, max_error), ...
         'Units', 'normalized', 'VerticalAlignment', 'top', 'BackgroundColor', 'white');
    
    sgtitle(sprintf('%s vs %s', labels{1}, labels{2}));
end

%% 유틸리티 함수
function saveFFDataToCSV(filename, data_ff)
    % Far-Field 데이터를 CSV 파일로 저장
    %
    % 입력:
    %   filename - 출력 파일 경로
    %   data_ff  - Far-Field 데이터 구조체
    
    fprintf('CSV 파일로 저장 중: %s\n', filename);
    
    fid = fopen(filename, 'w');
    
    if fid == -1
        error('파일을 생성할 수 없습니다: %s', filename);
    end
    
    % 헤더 작성
    fprintf(fid, 'Theta_deg,Phi_deg,E_theta_mag,E_theta_phase_deg,E_phi_mag,E_phi_phase_deg,E_total_dB\n');
    
    % 정규화
    E_total = sqrt(abs(data_ff.E_theta).^2 + abs(data_ff.E_phi).^2);
    E_max = max(E_total);
    
    % 데이터 작성
    for i = 1:length(data_ff.theta)
        theta_deg = data_ff.theta(i) * 180 / pi;
        phi_deg = data_ff.phi(i) * 180 / pi;
        
        E_theta_mag = abs(data_ff.E_theta(i));
        E_theta_phase = angle(data_ff.E_theta(i)) * 180 / pi;
        E_phi_mag = abs(data_ff.E_phi(i));
        E_phi_phase = angle(data_ff.E_phi(i)) * 180 / pi;
        E_total_dB = 20 * log10(E_total(i) / E_max + eps);
        
        fprintf(fid, '%.4f,%.4f,%.6e,%.4f,%.6e,%.4f,%.4f\n', ...
                theta_deg, phi_deg, E_theta_mag, E_theta_phase, ...
                E_phi_mag, E_phi_phase, E_total_dB);
    end
    
    fclose(fid);
    
    fprintf('CSV 저장 완료: %d 포인트\n', length(data_ff.theta));
end

function saveFFDataToMAT(filename, data_ff, params, metadata)
    % Far-Field 데이터를 MAT 파일로 저장
    %
    % 입력:
    %   filename - 출력 파일 경로
    %   data_ff  - Far-Field 데이터 구조체
    %   params   - 파라미터 구조체
    %   metadata - 추가 메타데이터 (선택적)
    
    if nargin < 4
        metadata = struct();
    end
    
    fprintf('MAT 파일로 저장 중: %s\n', filename);
    
    % 저장 구조체 생성
    save_data = struct();
    save_data.data_ff = data_ff;
    save_data.params = params;
    save_data.metadata = metadata;
    save_data.metadata.created = datestr(now);
    save_data.metadata.version = '1.0';
    
    save(filename, '-struct', 'save_data');
    
    fprintf('MAT 저장 완료\n');
end

function [data_ff, params, metadata] = loadFFDataFromMAT(filename)
    % MAT 파일에서 Far-Field 데이터 로드
    %
    % 입력:
    %   filename - 입력 파일 경로
    %
    % 출력:
    %   data_ff  - Far-Field 데이터 구조체
    %   params   - 파라미터 구조체
    %   metadata - 메타데이터
    
    fprintf('MAT 파일 로드 중: %s\n', filename);
    
    loaded = load(filename);
    
    if isfield(loaded, 'data_ff')
        data_ff = loaded.data_ff;
    else
        error('유효한 Far-Field 데이터가 없습니다.');
    end
    
    if isfield(loaded, 'params')
        params = loaded.params;
    else
        params = struct();
    end
    
    if isfield(loaded, 'metadata')
        metadata = loaded.metadata;
    else
        metadata = struct();
    end
    
    fprintf('MAT 로드 완료\n');
end

function printSummary(data_ff, params)
    % Far-Field 데이터 요약 출력
    %
    % 입력:
    %   data_ff - Far-Field 데이터 구조체
    %   params  - 파라미터 구조체
    
    fprintf('\n');
    fprintf('================================================================================\n');
    fprintf('                         FAR-FIELD DATA SUMMARY\n');
    fprintf('================================================================================\n\n');
    
    % 기본 정보
    fprintf('주파수: %.4f GHz\n', params.frequency / 1e9);
    fprintf('파장: %.4f mm\n', (3e8 / params.frequency) * 1000);
    fprintf('데이터 포인트: %d\n', length(data_ff.theta));
    
    % 각도 범위
    fprintf('\n각도 범위:\n');
    fprintf('  Theta: %.1f° ~ %.1f°\n', min(data_ff.theta) * 180 / pi, max(data_ff.theta) * 180 / pi);
    fprintf('  Phi: %.1f° ~ %.1f°\n', min(data_ff.phi) * 180 / pi, max(data_ff.phi) * 180 / pi);
    
    % 안테나 파라미터
    fprintf('\n안테나 파라미터:\n');
    
    directivity = calculateDirectivity(data_ff);
    fprintf('  지향성: %.2f dBi\n', directivity);
    
    [hpbw_E, ~] = calculateBeamwidth(data_ff, 0);
    [hpbw_H, ~] = calculateBeamwidth(data_ff, pi/2);
    fprintf('  HPBW (E-plane): %.2f°\n', hpbw_E * 180 / pi);
    fprintf('  HPBW (H-plane): %.2f°\n', hpbw_H * 180 / pi);
    
    [sll_E, ~] = calculateSidelobeLevel(data_ff, 0);
    [sll_H, ~] = calculateSidelobeLevel(data_ff, pi/2);
    fprintf('  SLL (E-plane): %.2f dB\n', sll_E);
    fprintf('  SLL (H-plane): %.2f dB\n', sll_H);
    
    % 빔 방향
    [beam_theta, beam_phi] = findBeamDirection(data_ff);
    fprintf('  빔 방향: Theta=%.2f°, Phi=%.2f°\n', beam_theta * 180 / pi, beam_phi * 180 / pi);
    
    fprintf('\n================================================================================\n');
end

function [beam_theta, beam_phi] = findBeamDirection(data_ff)
    % 빔 최대 방향 찾기
    %
    % 입력:
    %   data_ff - Far-Field 데이터 구조체
    %
    % 출력:
    %   beam_theta, beam_phi - 빔 최대 방향 (rad)
    
    E_total = sqrt(abs(data_ff.E_theta).^2 + abs(data_ff.E_phi).^2);
    [~, max_idx] = max(E_total);
    
    beam_theta = data_ff.theta(max_idx);
    beam_phi = data_ff.phi(max_idx);
end

function data_ff_rotated = rotatePattern(data_ff, rotation_angles)
    % 패턴 회전
    %
    % 입력:
    %   data_ff         - Far-Field 데이터 구조체
    %   rotation_angles - [alpha, beta, gamma] 오일러 각 (rad)
    %
    % 출력:
    %   data_ff_rotated - 회전된 Far-Field 데이터
    
    fprintf('패턴 회전 중...\n');
    fprintf('  회전 각도: [%.2f°, %.2f°, %.2f°]\n', rotation_angles * 180 / pi);
    
    alpha = rotation_angles(1);  % Z축 회전
    beta = rotation_angles(2);   % Y축 회전
    gamma = rotation_angles(3);  % Z축 회전
    
    % 회전 행렬 (Z-Y-Z 오일러 각)
    Rz1 = [cos(alpha), -sin(alpha), 0; sin(alpha), cos(alpha), 0; 0, 0, 1];
    Ry = [cos(beta), 0, sin(beta); 0, 1, 0; -sin(beta), 0, cos(beta)];
    Rz2 = [cos(gamma), -sin(gamma), 0; sin(gamma), cos(gamma), 0; 0, 0, 1];
    
    R = Rz2 * Ry * Rz1;
    
    data_ff_rotated = data_ff;
    n_points = length(data_ff.theta);
    
    for i = 1:n_points
        theta = data_ff.theta(i);
        phi = data_ff.phi(i);
        
        % 구면 좌표를 직교 좌표로 변환
        x = sin(theta) * cos(phi);
        y = sin(theta) * sin(phi);
        z = cos(theta);
        
        % 회전 적용
        xyz_rotated = R * [x; y; z];
        
        % 직교 좌표를 구면 좌표로 변환
        r = norm(xyz_rotated);
        theta_new = acos(xyz_rotated(3) / r);
        phi_new = atan2(xyz_rotated(2), xyz_rotated(1));
        
        if phi_new < 0
            phi_new = phi_new + 2 * pi;
        end
        
        data_ff_rotated.theta(i) = theta_new;
        data_ff_rotated.phi(i) = phi_new;
    end
    
    fprintf('패턴 회전 완료\n');
end

%% 데이터 생성 (테스트용) 함수
function data_nf = generateTestNFData(params)
    % 테스트용 Near-Field 데이터 생성
    %
    % 입력:
    %   params - 파라미터 구조체
    %     .frequency   - 주파수 (Hz)
    %     .scan_radius - 스캔 반경 (m)
    %     .n_phi       - phi 방향 포인트 수
    %     .n_z         - z 방향 포인트 수
    %     .z_range     - z 범위 [z_min, z_max] (m)
    %     .antenna_type - 안테나 유형 ('dipole', 'horn', 'array')
    %
    % 출력:
    %   data_nf - 생성된 Near-Field 데이터 구조체
    
    fprintf('테스트용 Near-Field 데이터 생성 중...\n');
    
    % 기본 파라미터
    if ~isfield(params, 'frequency')
        params.frequency = 10e9;
    end
    if ~isfield(params, 'scan_radius')
        params.scan_radius = 0.5;
    end
    if ~isfield(params, 'n_phi')
        params.n_phi = 120;
    end
    if ~isfield(params, 'n_z')
        params.n_z = 100;
    end
    if ~isfield(params, 'z_range')
        params.z_range = [-0.3, 0.3];
    end
    if ~isfield(params, 'antenna_type')
        params.antenna_type = 'horn';
    end
    
    % 물리 상수
    c = 3e8;
    lambda = c / params.frequency;
    k = 2 * pi / lambda;
    
    % 좌표 생성
    phi_vec = linspace(0, 2*pi, params.n_phi + 1);
    phi_vec = phi_vec(1:end-1);  % 마지막 점 제거 (주기성)
    z_vec = linspace(params.z_range(1), params.z_range(2), params.n_z);
    
    [PHI, Z] = meshgrid(phi_vec, z_vec);
    
    n_points = numel(PHI);
    
    data_nf.phi = PHI(:);
    data_nf.z = Z(:);
    data_nf.r = params.scan_radius * ones(n_points, 1);
    data_nf.frequency = params.frequency;
    data_nf.scan_type = 'cylindrical';
    data_nf.scan_radius = params.scan_radius;
    
    % 안테나 유형에 따른 필드 생성
    switch lower(params.antenna_type)
        case 'dipole'
            % 단순 다이폴 안테나
            % E_z 성분만 존재
            E_z_complex = zeros(n_points, 1);
            
            for i = 1:n_points
                phi = data_nf.phi(i);
                z = data_nf.z(i);
                rho = params.scan_radius;
                
                % 거리 계산
                R = sqrt(rho^2 + z^2);
                
                % 다이폴 패턴 (sin 패턴)
                theta_src = atan2(rho, z);
                pattern = sin(theta_src);
                
                % 위상 (구면파)
                phase = -k * R;
                
                % 진폭 (1/R 감쇠)
                amplitude = pattern / R;
                
                E_z_complex(i) = amplitude * exp(1j * phase);
            end
            
            % 노이즈 추가
            noise_level = 0.01;
            E_z_complex = E_z_complex + noise_level * max(abs(E_z_complex)) * ...
                          (randn(n_points, 1) + 1j * randn(n_points, 1));
            
            data_nf.E = [abs(E_z_complex), angle(E_z_complex)];
            
        case 'horn'
            % 혼 안테나
            E_z_complex = zeros(n_points, 1);
            E_phi_complex = zeros(n_points, 1);
            
            % 혼 파라미터
            aperture_width = 3 * lambda;
            aperture_height = 2 * lambda;
            
            for i = 1:n_points
                phi = data_nf.phi(i);
                z = data_nf.z(i);
                rho = params.scan_radius;
                
                % 거리 계산
                R = sqrt(rho^2 + z^2);
                
                % 혼 안테나 패턴 (코사인 테이퍼)
                theta_src = atan2(rho, abs(z) + 0.01);
                
                % E-plane 패턴 (z 방향)
                u_E = k * aperture_height / 2 * sin(theta_src) * cos(phi);
                if abs(u_E) < 0.01
                    pattern_E = 1;
                else
                    pattern_E = sin(u_E) / u_E;
                end
                
                % H-plane 패턴 (phi 방향)
                u_H = k * aperture_width / 2 * sin(theta_src) * sin(phi);
                if abs(u_H) < 0.01
                    pattern_H = 1;
                elseif abs(abs(u_H) - pi/2) < 0.01
                    pattern_H = 0.5;
                else
                    pattern_H = cos(u_H) / (1 - (2*u_H/pi)^2);
                end
                
                % 총 패턴
                pattern = abs(pattern_E * pattern_H) * cos(theta_src);
                
                % 위상 (구면파 + 애퍼처 위상)
                phase = -k * R;
                
                % 진폭 (1/R 감쇠)
                amplitude = pattern / R;
                
                % 편파 성분
                E_z_complex(i) = amplitude * cos(phi) * exp(1j * phase);
                E_phi_complex(i) = -amplitude * sin(phi) * 0.1 * exp(1j * phase);  % 교차 편파
            end
            
            % 정규화
            E_z_complex = E_z_complex / max(abs(E_z_complex));
            E_phi_complex = E_phi_complex / max(abs(E_z_complex));
            
            % 노이즈 추가
            noise_level = 0.005;
            E_z_complex = E_z_complex + noise_level * (randn(n_points, 1) + 1j * randn(n_points, 1));
            E_phi_complex = E_phi_complex + noise_level * (randn(n_points, 1) + 1j * randn(n_points, 1));
            
            data_nf.E = [abs(E_z_complex), angle(E_z_complex), abs(E_phi_complex), angle(E_phi_complex)];
            
        case 'array'
            % 배열 안테나
            E_z_complex = zeros(n_points, 1);
            
            % 배열 파라미터
            n_elements_x = 4;
            n_elements_y = 4;
            element_spacing = lambda / 2;
            
            % 요소 위치
            element_x = ((1:n_elements_x) - (n_elements_x + 1) / 2) * element_spacing;
            element_y = ((1:n_elements_y) - (n_elements_y + 1) / 2) * element_spacing;
            
            for i = 1:n_points
                phi = data_nf.phi(i);
                z = data_nf.z(i);
                rho = params.scan_radius;
                
                % 관측점 좌표
                x_obs = rho * cos(phi);
                y_obs = rho * sin(phi);
                z_obs = z;
                
                % 배열 요소 기여 합산
                E_sum = 0;
                
                for ix = 1:n_elements_x
                    for iy = 1:n_elements_y
                        % 요소에서 관측점까지의 거리
                        dx = x_obs - element_x(ix);
                        dy = y_obs - element_y(iy);
                        dz = z_obs;
                        
                        R_elem = sqrt(dx^2 + dy^2 + dz^2);
                        
                        % 요소 패턴 (간단한 코사인)
                        theta_elem = atan2(sqrt(dx^2 + dy^2), dz);
                        elem_pattern = cos(theta_elem)^0.5;
                        
                        % 위상 (구면파)
                        phase_elem = -k * R_elem;
                        
                        % 기여 합산
                        E_sum = E_sum + elem_pattern / R_elem * exp(1j * phase_elem);
                    end
                end
                
                E_z_complex(i) = E_sum;
            end
            
            % 정규화
            E_z_complex = E_z_complex / max(abs(E_z_complex));
            
            % 노이즈 추가
            noise_level = 0.01;
            E_z_complex = E_z_complex + noise_level * (randn(n_points, 1) + 1j * randn(n_points, 1));
            
            data_nf.E = [abs(E_z_complex), angle(E_z_complex)];
            
        case 'patch'
            % 패치 안테나
            E_z_complex = zeros(n_points, 1);
            E_phi_complex = zeros(n_points, 1);
            
            % 패치 파라미터
            patch_length = lambda / 2;
            patch_width = lambda / 2;
            
            for i = 1:n_points
                phi = data_nf.phi(i);
                z = data_nf.z(i);
                rho = params.scan_radius;
                
                % 거리 계산
                R = sqrt(rho^2 + z^2);
                theta_src = atan2(rho, abs(z) + 0.001);
                
                % 패치 안테나 패턴
                % E-plane
                kL = k * patch_length;
                pattern_E = cos(kL/2 * sin(theta_src) * cos(phi));
                
                % H-plane
                kW = k * patch_width;
                u = kW/2 * sin(theta_src) * sin(phi);
                if abs(u) < 0.001
                    pattern_H = 1;
                else
                    pattern_H = sin(u) / u;
                end
                
                % 총 패턴
                pattern = abs(pattern_E * pattern_H);
                
                % 위상
                phase = -k * R;
                
                % 진폭
                amplitude = pattern / R;
                
                % 편파 성분
                E_z_complex(i) = amplitude * exp(1j * phase);
                E_phi_complex(i) = amplitude * 0.05 * exp(1j * (phase + pi/4));  % 교차 편파
            end
            
            % 정규화
            max_val = max(abs(E_z_complex));
            E_z_complex = E_z_complex / max_val;
            E_phi_complex = E_phi_complex / max_val;
            
            % 노이즈 추가
            noise_level = 0.005;
            E_z_complex = E_z_complex + noise_level * (randn(n_points, 1) + 1j * randn(n_points, 1));
            E_phi_complex = E_phi_complex + noise_level * (randn(n_points, 1) + 1j * randn(n_points, 1));
            
            data_nf.E = [abs(E_z_complex), angle(E_z_complex), abs(E_phi_complex), angle(E_phi_complex)];
            
        otherwise
            error('알 수 없는 안테나 유형: %s', params.antenna_type);
    end
    
    fprintf('테스트 데이터 생성 완료:\n');
    fprintf('  안테나 유형: %s\n', params.antenna_type);
    fprintf('  주파수: %.3f GHz\n', params.frequency / 1e9);
    fprintf('  스캔 반경: %.3f m\n', params.scan_radius);
    fprintf('  데이터 포인트: %d (phi=%d, z=%d)\n', n_points, params.n_phi, params.n_z);
end

function plotTestNFData(data_nf)
    % 테스트 Near-Field 데이터 시각화
    %
    % 입력:
    %   data_nf - Near-Field 데이터 구조체
    
    figure('Position', [100, 100, 1200, 800]);
    
    % 고유 좌표값
    phi_unique = unique(data_nf.phi);
    z_unique = unique(data_nf.z);
    
    n_phi = length(phi_unique);
    n_z = length(z_unique);
    
    % 2D 배열로 재구성
    E_mag = reshape(data_nf.E(:, 1), n_z, n_phi);
    E_phase = reshape(data_nf.E(:, 2), n_z, n_phi);
    
    % 진폭 (dB)
    E_mag_dB = 20 * log10(E_mag / max(E_mag(:)) + eps);
    
    % 진폭 플롯
    subplot(2, 2, 1);
    imagesc(phi_unique * 180 / pi, z_unique * 1000, E_mag_dB);
    colorbar;
    caxis([-40, 0]);
    xlabel('Phi (degrees)');
    ylabel('Z (mm)');
    title('Near-Field Amplitude (dB)');
    colormap(gca, 'jet');
    
    % 위상 플롯
    subplot(2, 2, 2);
    imagesc(phi_unique * 180 / pi, z_unique * 1000, E_phase * 180 / pi);
    colorbar;
    xlabel('Phi (degrees)');
    ylabel('Z (mm)');
    title('Near-Field Phase (degrees)');
    colormap(gca, 'hsv');
    
    % phi 컷 (z=0)
    subplot(2, 2, 3);
    [~, z_center_idx] = min(abs(z_unique));
    plot(phi_unique * 180 / pi, E_mag_dB(z_center_idx, :), 'b-', 'LineWidth', 2);
    xlabel('Phi (degrees)');
    ylabel('Amplitude (dB)');
    title(sprintf('Phi Cut at Z = %.1f mm', z_unique(z_center_idx) * 1000));
    xlim([0, 360]);
    ylim([-40, 0]);
    grid on;
    
    % z 컷 (phi=0)
    subplot(2, 2, 4);
    [~, phi_zero_idx] = min(abs(phi_unique));
    plot(z_unique * 1000, E_mag_dB(:, phi_zero_idx), 'r-', 'LineWidth', 2);
    xlabel('Z (mm)');
    ylabel('Amplitude (dB)');
    title(sprintf('Z Cut at Phi = %.1f°', phi_unique(phi_zero_idx) * 180 / pi));
    ylim([-40, 0]);
    grid on;
    
    sgtitle(sprintf('Near-Field Test Data (f = %.3f GHz)', data_nf.frequency / 1e9));
end

%% 고급 시각화 함수
function plot3DPatternInteractive(data_ff)
    % 인터랙티브 3D 패턴 뷰어
    %
    % 입력:
    %   data_ff - Far-Field 데이터 구조체
    
    fprintf('인터랙티브 3D 패턴 뷰어 생성 중...\n');
    
    % 데이터 준비
    theta_unique = unique(data_ff.theta);
    phi_unique = unique(data_ff.phi);
    
    n_theta = length(theta_unique);
    n_phi = length(phi_unique);
    
    E_total = sqrt(abs(data_ff.E_theta).^2 + abs(data_ff.E_phi).^2);
    E_total_dB = 20 * log10(E_total / max(E_total) + eps);
    
    % 2D 배열로 재구성
    E_2D = reshape(E_total_dB, n_theta, n_phi);
    [PHI, THETA] = meshgrid(phi_unique, theta_unique);
    
    % dB 값을 반경으로 변환 (동적 범위 조정)
    dynamic_range = 40;
    R = E_2D + dynamic_range;
    R(R < 0) = 0;
    R = R / dynamic_range;  % 0~1 정규화
    
    % 구면 좌표를 직교 좌표로 변환
    X = R .* sin(THETA) .* cos(PHI);
    Y = R .* sin(THETA) .* sin(PHI);
    Z = R .* cos(THETA);
    
    % Figure 생성
    fig = figure('Position', [100, 100, 1000, 800], 'Name', '3D Pattern Viewer');
    
    % 3D 서피스 플롯
    ax = axes('Parent', fig, 'Position', [0.1, 0.2, 0.8, 0.7]);
    
    h_surf = surf(ax, X, Y, Z, E_2D, 'EdgeColor', 'none', 'FaceAlpha', 0.9);
    
    colormap(ax, 'jet');
    c = colorbar(ax);
    c.Label.String = 'Normalized Pattern (dB)';
    caxis(ax, [-dynamic_range, 0]);
    
    xlabel(ax, 'X');
    ylabel(ax, 'Y');
    zlabel(ax, 'Z');
    title(ax, '3D Radiation Pattern');
    
    axis(ax, 'equal');
    grid(ax, 'on');
    
    % 조명 추가
    light('Position', [1, 1, 1], 'Style', 'infinite');
    lighting gouraud;
    material dull;
    
    % 회전 활성화
    rotate3d(ax, 'on');
    
    % UI 컨트롤 추가
    % 동적 범위 슬라이더
    uicontrol('Parent', fig, 'Style', 'text', 'String', 'Dynamic Range (dB):', ...
              'Position', [50, 50, 120, 20], 'HorizontalAlignment', 'left');
    
    slider_range = uicontrol('Parent', fig, 'Style', 'slider', ...
                             'Position', [170, 50, 200, 20], ...
                             'Min', 10, 'Max', 60, 'Value', dynamic_range, ...
                             'Callback', @updateDynamicRange);
    
    uicontrol('Parent', fig, 'Style', 'text', 'String', sprintf('%.0f dB', dynamic_range), ...
              'Position', [380, 50, 50, 20], 'Tag', 'rangeLabel');
    
    % 투명도 슬라이더
    uicontrol('Parent', fig, 'Style', 'text', 'String', 'Transparency:', ...
              'Position', [450, 50, 80, 20], 'HorizontalAlignment', 'left');
    
    slider_alpha = uicontrol('Parent', fig, 'Style', 'slider', ...
                             'Position', [530, 50, 150, 20], ...
                             'Min', 0.1, 'Max', 1, 'Value', 0.9, ...
                             'Callback', @updateTransparency);
    
    % 컬러맵 선택
    uicontrol('Parent', fig, 'Style', 'text', 'String', 'Colormap:', ...
              'Position', [700, 50, 60, 20], 'HorizontalAlignment', 'left');
    
    popup_cmap = uicontrol('Parent', fig, 'Style', 'popupmenu', ...
                           'Position', [760, 48, 100, 25], ...
                           'String', {'jet', 'hot', 'cool', 'parula', 'turbo', 'hsv'}, ...
                           'Callback', @updateColormap);
    
    % 뷰 버튼
    uicontrol('Parent', fig, 'Style', 'pushbutton', 'String', 'XY View', ...
              'Position', [50, 15, 70, 25], 'Callback', @(~,~) view(ax, 0, 90));
    
    uicontrol('Parent', fig, 'Style', 'pushbutton', 'String', 'XZ View', ...
              'Position', [130, 15, 70, 25], 'Callback', @(~,~) view(ax, 0, 0));
    
    uicontrol('Parent', fig, 'Style', 'pushbutton', 'String', 'YZ View', ...
              'Position', [210, 15, 70, 25], 'Callback', @(~,~) view(ax, 90, 0));
    
    uicontrol('Parent', fig, 'Style', 'pushbutton', 'String', '3D View', ...
              'Position', [290, 15, 70, 25], 'Callback', @(~,~) view(ax, -37.5, 30));
    
    % 내보내기 버튼
    uicontrol('Parent', fig, 'Style', 'pushbutton', 'String', 'Export Image', ...
              'Position', [800, 15, 90, 25], 'Callback', @exportImage);
    
    % 중첩 함수들
    function updateDynamicRange(src, ~)
        new_range = src.Value;
        
        R_new = E_2D + new_range;
        R_new(R_new < 0) = 0;
        R_new = R_new / new_range;
        
        X_new = R_new .* sin(THETA) .* cos(PHI);
        Y_new = R_new .* sin(THETA) .* sin(PHI);
        Z_new = R_new .* cos(THETA);
        
        set(h_surf, 'XData', X_new, 'YData', Y_new, 'ZData', Z_new);
        caxis(ax, [-new_range, 0]);
        
        label = findobj(fig, 'Tag', 'rangeLabel');
        set(label, 'String', sprintf('%.0f dB', new_range));
    end
    
    function updateTransparency(src, ~)
        set(h_surf, 'FaceAlpha', src.Value);
    end
    
    function updateColormap(src, ~)
        cmaps = {'jet', 'hot', 'cool', 'parula', 'turbo', 'hsv'};
        colormap(ax, cmaps{src.Value});
    end
    
    function exportImage(~, ~)
        [file, path] = uiputfile({'*.png'; '*.jpg'; '*.tif'; '*.pdf'}, 'Save Image As');
        if file ~= 0
            exportgraphics(ax, fullfile(path, file), 'Resolution', 300);
            fprintf('이미지 저장 완료: %s\n', fullfile(path, file));
        end
    end
    
    fprintf('3D 패턴 뷰어 생성 완료\n');
end

function plotPolarContour(data_ff, dynamic_range)
    % 극좌표 등고선 플롯
    %
    % 입력:
    %   data_ff       - Far-Field 데이터 구조체
    %   dynamic_range - 동적 범위 (dB)
    
    if nargin < 2
        dynamic_range = 40;
    end
    
    figure('Position', [100, 100, 800, 800]);
    
    % 데이터 준비
    theta_unique = unique(data_ff.theta);
    phi_unique = unique(data_ff.phi);
    
    n_theta = length(theta_unique);
    n_phi = length(phi_unique);
    
    E_total = sqrt(abs(data_ff.E_theta).^2 + abs(data_ff.E_phi).^2);
    E_total_dB = 20 * log10(E_total / max(E_total) + eps);
    
    % 2D 배열로 재구성
    E_2D = reshape(E_total_dB, n_theta, n_phi);
    [PHI, THETA] = meshgrid(phi_unique, theta_unique);
    
    % 극좌표 변환 (theta를 반경으로)
    X = THETA .* cos(PHI);
    Y = THETA .* sin(PHI);
    
    % 등고선 플롯
    contour_levels = -dynamic_range:3:0;
    
    contourf(X * 180 / pi, Y * 180 / pi, E_2D, contour_levels);
    
    colormap('jet');
    c = colorbar;
    c.Label.String = 'Normalized Pattern (dB)';
    caxis([-dynamic_range, 0]);
    
    % 동심원 그리드 추가
    hold on;
    theta_circles = [30, 60, 90, 120, 150, 180] * pi / 180;
    phi_line = linspace(0, 2*pi, 100);
    
    for tc = theta_circles
        plot(tc * 180 / pi * cos(phi_line), tc * 180 / pi * sin(phi_line), 'k--', 'LineWidth', 0.5);
    end
    
    % 방사선 그리드 추가
    phi_lines = (0:30:330) * pi / 180;
    for pl = phi_lines
        plot([0, 180 * cos(pl)], [0, 180 * sin(pl)], 'k--', 'LineWidth', 0.5);
    end
    hold off;
    
    axis equal;
    xlim([-200, 200]);
    ylim([-200, 200]);
    
    xlabel('Theta × cos(Phi) (degrees)');
    ylabel('Theta × sin(Phi) (degrees)');
    title('Polar Contour Pattern');
    
    % 각도 레이블 추가
    for pl = phi_lines
        text(190 * cos(pl), 190 * sin(pl), sprintf('%.0f°', pl * 180 / pi), ...
             'HorizontalAlignment', 'center', 'FontSize', 8);
    end
end

function plotWaterfallPattern(data_ff, phi_cuts)
    % 워터폴 패턴 플롯
    %
    % 입력:
    %   data_ff  - Far-Field 데이터 구조체
    %   phi_cuts - phi 컷 각도 배열 (rad)
    
    if nargin < 2
        phi_cuts = (0:15:180) * pi / 180;
    end
    
    figure('Position', [100, 100, 1000, 600]);
    
    theta_unique = unique(data_ff.theta);
    n_cuts = length(phi_cuts);
    
    colors = parula(n_cuts);
    
    hold on;
    for i = 1:n_cuts
        phi_target = phi_cuts(i);
        tol = 0.02;
        idx = abs(data_ff.phi - phi_target) < tol;
        
        if sum(idx) == 0
            continue;
        end
        
        theta_cut = data_ff.theta(idx);
        E_theta_cut = data_ff.E_theta(idx);
        E_phi_cut = data_ff.E_phi(idx);
        
        E_total = sqrt(abs(E_theta_cut).^2 + abs(E_phi_cut).^2);
        E_total_dB = 20 * log10(E_total / max(E_total) + eps);
        
        % 오프셋 추가하여 워터폴 효과
        offset = (i - 1) * 5;
        
        plot3(theta_cut * 180 / pi, ones(size(theta_cut)) * phi_target * 180 / pi, ...
              E_total_dB + offset, 'Color', colors(i, :), 'LineWidth', 1.5);
    end
    hold off;
    
    xlabel('Theta (degrees)');
    ylabel('Phi (degrees)');
    zlabel('Normalized Pattern (dB)');
    title('Waterfall Pattern Plot');
    
    view(-30, 30);
    grid on;
    
    colormap(parula);
    c = colorbar;
    c.Label.String = 'Phi (degrees)';
    caxis([min(phi_cuts), max(phi_cuts)] * 180 / pi);
end

%% 보고서 생성 함수
function generateReport(data_nf, data_ff, params, output_filename)
    % HTML 보고서 생성
    %
    % 입력:
    %   data_nf         - Near-Field 데이터 구조체
    %   data_ff         - Far-Field 데이터 구조체
    %   params          - 파라미터 구조체
    %   output_filename - 출력 파일 경로
    
    if nargin < 4
        output_filename = 'nf2ff_report.html';
    end
    
    fprintf('HTML 보고서 생성 중: %s\n', output_filename);
    
    % 안테나 파라미터 계산
    directivity = calculateDirectivity(data_ff);
    [hpbw_E, ~] = calculateBeamwidth(data_ff, 0);
    [hpbw_H, ~] = calculateBeamwidth(data_ff, pi/2);
    [sll_E, ~] = calculateSidelobeLevel(data_ff, 0);
    [sll_H, ~] = calculateSidelobeLevel(data_ff, pi/2);
    [beam_theta, beam_phi] = findBeamDirection(data_ff);
    
    % 임시 이미지 파일 생성
    temp_dir = tempdir;
    
    % 3D 패턴 이미지
    fig1 = figure('Visible', 'off', 'Position', [0, 0, 800, 600]);
    plot3DPattern(data_ff, 40);
    pattern_3d_file = fullfile(temp_dir, 'pattern_3d.png');
    saveas(fig1, pattern_3d_file);
    close(fig1);
    
    % 2D 패턴 컷 이미지
    fig2 = figure('Visible', 'off', 'Position', [0, 0, 1000, 400]);
    subplot(1, 2, 1);
    plotPatternCut(data_ff, 0, 'E-plane');
    subplot(1, 2, 2);
    plotPatternCut(data_ff, pi/2, 'H-plane');
    pattern_cuts_file = fullfile(temp_dir, 'pattern_cuts.png');
    saveas(fig2, pattern_cuts_file);
    close(fig2);
    
    % HTML 생성
    fid = fopen(output_filename, 'w');
    
    fprintf(fid, '<!DOCTYPE html>\n');
    fprintf(fid, '<html lang="ko">\n');
    fprintf(fid, '<head>\n');
    fprintf(fid, '    <meta charset="UTF-8">\n');
    fprintf(fid, '    <meta name="viewport" content="width=device-width, initial-scale=1.0">\n');
    fprintf(fid, '    <title>NF2FF Analysis Report</title>\n');
    fprintf(fid, '    <style>\n');
    fprintf(fid, '        body { font-family: Arial, sans-serif; margin: 40px; background-color: #f5f5f5; }\n');
    fprintf(fid, '        .container { max-width: 1200px; margin: 0 auto; background-color: white; padding: 30px; box-shadow: 0 0 10px rgba(0,0,0,0.1); }\n');
    fprintf(fid, '        h1 { color: #333; border-bottom: 3px solid #4CAF50; padding-bottom: 10px; }\n');
    fprintf(fid, '        h2 { color: #4CAF50; margin-top: 30px; }\n');
    fprintf(fid, '        table { border-collapse: collapse; width: 100%%; margin: 20px 0; }\n');
    fprintf(fid, '        th, td { border: 1px solid #ddd; padding: 12px; text-align: left; }\n');
    fprintf(fid, '        th { background-color: #4CAF50; color: white; }\n');
    fprintf(fid, '        tr:nth-child(even) { background-color: #f9f9f9; }\n');
    fprintf(fid, '        .image-container { text-align: center; margin: 20px 0; }\n');
    fprintf(fid, '        img { max-width: 100%%; height: auto; border: 1px solid #ddd; }\n');
    fprintf(fid, '        .highlight { background-color: #e8f5e9; padding: 15px; border-radius: 5px; margin: 15px 0; }\n');
    fprintf(fid, '        .footer { margin-top: 40px; padding-top: 20px; border-top: 1px solid #ddd; color: #666; font-size: 12px; }\n');
    fprintf(fid, '    </style>\n');
    fprintf(fid, '</head>\n');
    fprintf(fid, '<body>\n');
    fprintf(fid, '<div class="container">\n');
    
    % 헤더
    fprintf(fid, '    <h1>Near-Field to Far-Field Transformation Report</h1>\n');
    fprintf(fid, '    <p><strong>생성 일시:</strong> %s</p>\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'));
    
    % 측정 파라미터 섹션
    fprintf(fid, '    <h2>1. 측정 파라미터</h2>\n');
    fprintf(fid, '    <table>\n');
    fprintf(fid, '        <tr><th>파라미터</th><th>값</th><th>단위</th></tr>\n');
    fprintf(fid, '        <tr><td>주파수</td><td>%.4f</td><td>GHz</td></tr>\n', params.frequency / 1e9);
    fprintf(fid, '        <tr><td>파장</td><td>%.4f</td><td>mm</td></tr>\n', (3e8 / params.frequency) * 1000);
    fprintf(fid, '        <tr><td>스캔 반경</td><td>%.4f</td><td>m</td></tr>\n', params.scan_radius);
    
    if isfield(params, 'z_range')
        fprintf(fid, '        <tr><td>Z 범위</td><td>%.4f ~ %.4f</td><td>m</td></tr>\n', params.z_range(1), params.z_range(2));
    end
    
    fprintf(fid, '        <tr><td>데이터 포인트 수</td><td>%d</td><td>-</td></tr>\n', length(data_nf.phi));
    fprintf(fid, '    </table>\n');
    
    % 안테나 성능 섹션
    fprintf(fid, '    <h2>2. 안테나 성능 요약</h2>\n');
    fprintf(fid, '    <div class="highlight">\n');
    fprintf(fid, '        <h3>주요 성능 지표</h3>\n');
    fprintf(fid, '    </div>\n');
    fprintf(fid, '    <table>\n');
    fprintf(fid, '        <tr><th>파라미터</th><th>값</th><th>단위</th></tr>\n');
    fprintf(fid, '        <tr><td>지향성 (Directivity)</td><td>%.2f</td><td>dBi</td></tr>\n', directivity);
    fprintf(fid, '        <tr><td>HPBW (E-plane)</td><td>%.2f</td><td>degrees</td></tr>\n', hpbw_E * 180 / pi);
    fprintf(fid, '        <tr><td>HPBW (H-plane)</td><td>%.2f</td><td>degrees</td></tr>\n', hpbw_H * 180 / pi);
    fprintf(fid, '        <tr><td>SLL (E-plane)</td><td>%.2f</td><td>dB</td></tr>\n', sll_E);
    fprintf(fid, '        <tr><td>SLL (H-plane)</td><td>%.2f</td><td>dB</td></tr>\n', sll_H);
    fprintf(fid, '        <tr><td>빔 방향 (Theta)</td><td>%.2f</td><td>degrees</td></tr>\n', beam_theta * 180 / pi);
    fprintf(fid, '        <tr><td>빔 방향 (Phi)</td><td>%.2f</td><td>degrees</td></tr>\n', beam_phi * 180 / pi);
    fprintf(fid, '    </table>\n');
    
    % 3D 패턴 이미지
    fprintf(fid, '    <h2>3. 3D 방사 패턴</h2>\n');
    fprintf(fid, '    <div class="image-container">\n');
    
    % 이미지를 Base64로 인코딩하여 임베드
    pattern_3d_base64 = base64encode(pattern_3d_file);
    fprintf(fid, '        <img src="image/png;base64,%s" alt="3D Radiation Pattern">\n', pattern_3d_base64);
    fprintf(fid, '        <p><em>그림 1: 3D 방사 패턴</em></p>\n');
    fprintf(fid, '    </div>\n');
    
    % 2D 패턴 컷 이미지
    fprintf(fid, '    <h2>4. 2D 패턴 컷</h2>\n');
    fprintf(fid, '    <div class="image-container">\n');
    
    pattern_cuts_base64 = base64encode(pattern_cuts_file);
    fprintf(fid, '        <img src="image/png;base64,%s" alt="2D Pattern Cuts">\n', pattern_cuts_base64);
    fprintf(fid, '        <p><em>그림 2: E-plane 및 H-plane 패턴 컷</em></p>\n');
    fprintf(fid, '    </div>\n');
    
    % 처리 정보 섹션
    fprintf(fid, '    <h2>5. 처리 정보</h2>\n');
    fprintf(fid, '    <table>\n');
    fprintf(fid, '        <tr><th>항목</th><th>설명</th></tr>\n');
    fprintf(fid, '        <tr><td>변환 방법</td><td>원통형 Near-Field to Far-Field (Cylindrical NF2FF)</td></tr>\n');
    fprintf(fid, '        <tr><td>스캔 유형</td><td>원통형 스캔 (Cylindrical Scan)</td></tr>\n');
    
    if isfield(params, 'zero_padding_factor')
        fprintf(fid, '        <tr><td>제로 패딩 계수</td><td>%d</td></tr>\n', params.zero_padding_factor);
    end
    
    if isfield(params, 'window_type')
        fprintf(fid, '        <tr><td>윈도우 함수</td><td>%s</td></tr>\n', params.window_type);
    end
    
    fprintf(fid, '    </table>\n');
    
    % 푸터
    fprintf(fid, '    <div class="footer">\n');
    fprintf(fid, '        <p>본 보고서는 MATLAB Cylindrical NF2FF 변환 코드에 의해 자동 생성되었습니다.</p>\n');
    fprintf(fid, '        <p>© %s - Antenna Measurement Report</p>\n', datestr(now, 'yyyy'));
    fprintf(fid, '    </div>\n');
    
    fprintf(fid, '</div>\n');
    fprintf(fid, '</body>\n');
    fprintf(fid, '</html>\n');
    
    fclose(fid);
    
    % 임시 파일 삭제
    delete(pattern_3d_file);
    delete(pattern_cuts_file);
    
    fprintf('HTML 보고서 생성 완료: %s\n', output_filename);
end

function plotPatternCut(data_ff, phi_cut, title_str)
    % 단일 패턴 컷 플롯 (보고서용)
    %
    % 입력:
    %   data_ff   - Far-Field 데이터 구조체
    %   phi_cut   - phi 컷 각도 (rad)
    %   title_str - 제목 문자열
    
    tol = 0.02;
    idx = abs(data_ff.phi - phi_cut) < tol;
    
    theta_cut = data_ff.theta(idx);
    E_theta_cut = data_ff.E_theta(idx);
    E_phi_cut = data_ff.E_phi(idx);
    
    E_total = sqrt(abs(E_theta_cut).^2 + abs(E_phi_cut).^2);
    E_total_dB = 20 * log10(E_total / max(E_total) + eps);
    
    plot(theta_cut * 180 / pi, E_total_dB, 'b-', 'LineWidth', 2);
    
    xlabel('Theta (degrees)');
    ylabel('Normalized Pattern (dB)');
    title(title_str);
    xlim([0, 180]);
    ylim([-40, 0]);
    grid on;
end

function encoded = base64encode(filename)
    % 파일을 Base64로 인코딩
    %
    % 입력:
    %   filename - 파일 경로
    %
    % 출력:
    %   encoded - Base64 인코딩된 문자열
    
    fid = fopen(filename, 'rb');
    bytes = fread(fid, inf, 'uint8');
    fclose(fid);
    
    encoded = matlab.net.base64encode(bytes);
end

%% 배치 처리 함수
function results = batchProcessNF2FF(file_list, params, output_dir)
    % 다중 파일 배치 처리
    %
    % 입력:
    %   file_list  - 파일 경로 셀 배열
    %   params     - 공통 파라미터 구조체
    %   output_dir - 출력 디렉토리
    %
    % 출력:
    %   results - 결과 구조체 배열
    
    if nargin < 3
        output_dir = './output';
    end
    
    % 출력 디렉토리 생성
    if ~exist(output_dir, 'dir')
        mkdir(output_dir);
    end
    
    n_files = length(file_list);
    results = struct('filename', cell(n_files, 1), ...
                     'success', cell(n_files, 1), ...
                     'directivity', cell(n_files, 1), ...
                     'hpbw_E', cell(n_files, 1), ...
                     'hpbw_H', cell(n_files, 1), ...
                     'error_msg', cell(n_files, 1));
    
    fprintf('배치 처리 시작: %d 파일\n', n_files);
    fprintf('================================================================================\n');
    
    for i = 1:n_files
        fprintf('\n[%d/%d] 처리 중: %s\n', i, n_files, file_list{i});
        
        try
            % 데이터 로드
            data_nf = loadNFData(file_list{i});
            
            % 주파수 설정 (파일에서 읽거나 파라미터 사용)
            if isfield(data_nf, 'frequency')
                params_i = params;
                params_i.frequency = data_nf.frequency;
            else
                params_i = params;
            end
            
            % NF2FF 변환
            data_ff = cylindricalNF2FF(data_nf, params_i);
            
            % 결과 계산
            directivity = calculateDirectivity(data_ff);
            [hpbw_E, ~] = calculateBeamwidth(data_ff, 0);
            [hpbw_H, ~] = calculateBeamwidth(data_ff, pi/2);
            
            % 결과 저장
            results(i).filename = file_list{i};
            results(i).success = true;
            results(i).directivity = directivity;
            results(i).hpbw_E = hpbw_E * 180 / pi;
            results(i).hpbw_H = hpbw_H * 180 / pi;
            results(i).error_msg = '';
            
            % 출력 파일 생성
            [~, name, ~] = fileparts(file_list{i});
            
            % CSV 저장
            csv_file = fullfile(output_dir, [name, '_ff.csv']);
            saveFFDataToCSV(csv_file, data_ff);
            
            % MAT 저장
            mat_file = fullfile(output_dir, [name, '_ff.mat']);
            saveFFDataToMAT(mat_file, data_ff, params_i);
            
            % 패턴 이미지 저장
            fig = figure('Visible', 'off', 'Position', [0, 0, 1200, 500]);
            subplot(1, 2, 1);
            plotPatternCut(data_ff, 0, 'E-plane');
            subplot(1, 2, 2);
            plotPatternCut(data_ff, pi/2, 'H-plane');
            
            img_file = fullfile(output_dir, [name, '_pattern.png']);
            saveas(fig, img_file);
            close(fig);
            
            fprintf('  성공: 지향성=%.2f dBi, HPBW(E)=%.2f°, HPBW(H)=%.2f°\n', ...
                    directivity, results(i).hpbw_E, results(i).hpbw_H);
            
        catch ME
            results(i).filename = file_list{i};
            results(i).success = false;
            results(i).directivity = NaN;
            results(i).hpbw_E = NaN;
            results(i).hpbw_H = NaN;
            results(i).error_msg = ME.message;
            
            fprintf('  실패: %s\n', ME.message);
        end
    end
    
    % 요약 보고서 생성
    fprintf('\n================================================================================\n');
    fprintf('배치 처리 완료\n');
    fprintf('  성공: %d / %d\n', sum([results.success]), n_files);
    fprintf('  실패: %d / %d\n', sum(~[results.success]), n_files);
    
    % 요약 CSV 저장
    summary_file = fullfile(output_dir, 'batch_summary.csv');
    fid = fopen(summary_file, 'w');
    fprintf(fid, 'Filename,Success,Directivity_dBi,HPBW_E_deg,HPBW_H_deg,Error\n');
    
    for i = 1:n_files
        fprintf(fid, '%s,%d,%.2f,%.2f,%.2f,"%s"\n', ...
                results(i).filename, results(i).success, ...
                results(i).directivity, results(i).hpbw_E, results(i).hpbw_H, ...
                results(i).error_msg);
    end
    
    fclose(fid);
    fprintf('요약 파일 저장: %s\n', summary_file);
end

%% 주파수 스윕 처리 함수
function freq_results = frequencySweepNF2FF(data_nf_freq, params)
    % 다중 주파수 데이터 처리
    %
    % 입력:
    %   data_nf_freq - 주파수별 Near-Field 데이터 셀 배열 또는 구조체 배열
    %   params       - 파라미터 구조체 (주파수 배열 포함)
    %
    % 출력:
    %   freq_results - 주파수별 결과 구조체
    
    if iscell(data_nf_freq)
        n_freq = length(data_nf_freq);
    else
        n_freq = length(data_nf_freq);
    end
    
    fprintf('주파수 스윕 처리 시작: %d 주파수 포인트\n', n_freq);
    
    freq_results = struct();
    freq_results.frequencies = zeros(n_freq, 1);
    freq_results.directivity = zeros(n_freq, 1);
    freq_results.hpbw_E = zeros(n_freq, 1);
    freq_results.hpbw_H = zeros(n_freq, 1);
    freq_results.sll_E = zeros(n_freq, 1);
    freq_results.sll_H = zeros(n_freq, 1);
    freq_results.data_ff = cell(n_freq, 1);
    
    for i = 1:n_freq
        fprintf('\n[%d/%d] 주파수 처리 중...\n', i, n_freq);
        
        % 데이터 추출
        if iscell(data_nf_freq)
            data_nf_i = data_nf_freq{i};
        else
            data_nf_i = data_nf_freq(i);
        end
        
        % 주파수 설정
        if isfield(data_nf_i, 'frequency')
            params_i = params;
            params_i.frequency = data_nf_i.frequency;
        elseif isfield(params, 'frequencies')
            params_i = params;
            params_i.frequency = params.frequencies(i);
        else
            error('주파수 정보가 없습니다.');
        end
        
        freq_results.frequencies(i) = params_i.frequency;
        
        fprintf('  주파수: %.4f GHz\n', params_i.frequency / 1e9);
        
        % NF2FF 변환
        data_ff = cylindricalNF2FF(data_nf_i, params_i);
        freq_results.data_ff{i} = data_ff;
        
        % 파라미터 계산
        freq_results.directivity(i) = calculateDirectivity(data_ff);
        [hpbw_E, ~] = calculateBeamwidth(data_ff, 0);
        [hpbw_H, ~] = calculateBeamwidth(data_ff, pi/2);
        freq_results.hpbw_E(i) = hpbw_E * 180 / pi;
        freq_results.hpbw_H(i) = hpbw_H * 180 / pi;
        
        [sll_E, ~] = calculateSidelobeLevel(data_ff, 0);
        [sll_H, ~] = calculateSidelobeLevel(data_ff, pi/2);
        freq_results.sll_E(i) = sll_E;
        freq_results.sll_H(i) = sll_H;
        
        fprintf('  지향성: %.2f dBi, HPBW(E): %.2f°, HPBW(H): %.2f°\n', ...
                freq_results.directivity(i), freq_results.hpbw_E(i), freq_results.hpbw_H(i));
    end
    
    fprintf('\n주파수 스윕 처리 완료\n');
end

function plotFrequencySweepResults(freq_results)
    % 주파수 스윕 결과 시각화
    %
    % 입력:
    %   freq_results - frequencySweepNF2FF 함수의 출력
    
    freq_GHz = freq_results.frequencies / 1e9;
    
    figure('Position', [100, 100, 1200, 800]);
    
    % 지향성 vs 주파수
    subplot(2, 2, 1);
    plot(freq_GHz, freq_results.directivity, 'bo-', 'LineWidth', 2, 'MarkerSize', 8);
    xlabel('Frequency (GHz)');
    ylabel('Directivity (dBi)');
    title('Directivity vs Frequency');
    grid on;
    
    % HPBW vs 주파수
    subplot(2, 2, 2);
    plot(freq_GHz, freq_results.hpbw_E, 'bo-', 'LineWidth', 2, 'MarkerSize', 8, 'DisplayName', 'E-plane');
    hold on;
    plot(freq_GHz, freq_results.hpbw_H, 'rs-', 'LineWidth', 2, 'MarkerSize', 8, 'DisplayName', 'H-plane');
    hold off;
    xlabel('Frequency (GHz)');
    ylabel('HPBW (degrees)');
    title('HPBW vs Frequency');
    legend('Location', 'best');
    grid on;
    
    % SLL vs 주파수
    subplot(2, 2, 3);
    plot(freq_GHz, freq_results.sll_E, 'bo-', 'LineWidth', 2, 'MarkerSize', 8, 'DisplayName', 'E-plane');
    hold on;
    plot(freq_GHz, freq_results.sll_H, 'rs-', 'LineWidth', 2, 'MarkerSize', 8, 'DisplayName', 'H-plane');
    hold off;
    xlabel('Frequency (GHz)');
    ylabel('SLL (dB)');
    title('Sidelobe Level vs Frequency');
    legend('Location', 'best');
    grid on;
    
    % 패턴 오버레이
    subplot(2, 2, 4);
    n_freq = length(freq_results.frequencies);
    colors = jet(n_freq);
    
    hold on;
    for i = 1:n_freq
        data_ff = freq_results.data_ff{i};
        
        % E-plane 컷
        tol = 0.02;
        idx = abs(data_ff.phi - 0) < tol;
        theta_cut = data_ff.theta(idx);
        E_total = sqrt(abs(data_ff.E_theta(idx)).^2 + abs(data_ff.E_phi(idx)).^2);
        E_dB = 20 * log10(E_total / max(E_total) + eps);
        
        plot(theta_cut * 180 / pi, E_dB, 'Color', colors(i, :), 'LineWidth', 1.5, ...
             'DisplayName', sprintf('%.2f GHz', freq_GHz(i)));
    end
    hold off;
    
    xlabel('Theta (degrees)');
    ylabel('Normalized Pattern (dB)');
    title('E-plane Pattern vs Frequency');
    xlim([0, 180]);
    ylim([-40, 0]);
    legend('Location', 'best', 'NumColumns', 2);
    grid on;
    
    sgtitle('Frequency Sweep Analysis Results');
end

%% 에러 분석 함수
function error_analysis = analyzeTransformationError(data_ff_reference, data_ff_test)
    % NF2FF 변환 오차 분석
    %
    % 입력:
    %   data_ff_reference - 기준 Far-Field 데이터 (시뮬레이션 또는 직접 측정)
    %   data_ff_test      - 테스트 Far-Field 데이터 (NF2FF 변환 결과)
    %
    % 출력:
    %   error_analysis - 오차 분석 결과 구조체
    
    fprintf('변환 오차 분석 중...\n');
    
    error_analysis = struct();
    
    % 동일한 그리드 확인
    if length(data_ff_reference.theta) ~= length(data_ff_test.theta)
        warning('데이터 크기가 다릅니다. 보간을 수행합니다.');
        
        % 기준 데이터 그리드에 맞춰 보간
        data_ff_test_interp = interpolateFFData(data_ff_test, ...
                                                 data_ff_reference.theta, ...
                                                 data_ff_reference.phi);
    else
        data_ff_test_interp = data_ff_test;
    end
    
    % 총 전계 계산
    E_ref = sqrt(abs(data_ff_reference.E_theta).^2 + abs(data_ff_reference.E_phi).^2);
    E_test = sqrt(abs(data_ff_test_interp.E_theta).^2 + abs(data_ff_test_interp.E_phi).^2);
    
    % 정규화
    E_ref_norm = E_ref / max(E_ref);
    E_test_norm = E_test / max(E_test);
    
    % dB 변환
    E_ref_dB = 20 * log10(E_ref_norm + eps);
    E_test_dB = 20 * log10(E_test_norm + eps);
    
    % 선형 오차
    error_linear = E_test_norm - E_ref_norm;
    error_analysis.rms_linear = sqrt(mean(error_linear.^2));
    error_analysis.max_linear = max(abs(error_linear));
    error_analysis.mean_linear = mean(error_linear);
    
    % dB 오차
    error_dB = E_test_dB - E_ref_dB;
    
    % 메인 로브 영역 (>-3 dB)
    main_lobe_idx = E_ref_dB > -3;
    error_analysis.rms_dB_main_lobe = sqrt(mean(error_dB(main_lobe_idx).^2));
    error_analysis.max_dB_main_lobe = max(abs(error_dB(main_lobe_idx)));
    
    % 사이드 로브 영역 (-3 dB ~ -20 dB)
    side_lobe_idx = (E_ref_dB <= -3) & (E_ref_dB > -20);
    if sum(side_lobe_idx) > 0
        error_analysis.rms_dB_side_lobe = sqrt(mean(error_dB(side_lobe_idx).^2));
        error_analysis.max_dB_side_lobe = max(abs(error_dB(side_lobe_idx)));
    else
        error_analysis.rms_dB_side_lobe = NaN;
        error_analysis.max_dB_side_lobe = NaN;
    end
    
    % 전체 영역 (>-30 dB)
    valid_idx = E_ref_dB > -30;
    error_analysis.rms_dB_total = sqrt(mean(error_dB(valid_idx).^2));
    error_analysis.max_dB_total = max(abs(error_dB(valid_idx)));
    
    % 위상 오차 (복소수 기준)
    phase_ref = angle(data_ff_reference.E_theta);
    phase_test = angle(data_ff_test_interp.E_theta);
    phase_error = wrapToPi(phase_test - phase_ref);
    
    error_analysis.rms_phase_deg = sqrt(mean(phase_error(main_lobe_idx).^2)) * 180 / pi;
    error_analysis.max_phase_deg = max(abs(phase_error(main_lobe_idx))) * 180 / pi;
    
    % 상관 계수
    correlation = corrcoef(E_ref_norm, E_test_norm);
    error_analysis.correlation = correlation(1, 2);
    
    % EMFE (Equivalent Mean-square Far-field Error)
    error_analysis.emfe = 10 * log10(mean(abs(E_test_norm - E_ref_norm).^2) / mean(E_ref_norm.^2));
    
    % 결과 출력
    fprintf('\n오차 분석 결과:\n');
    fprintf('================================================================================\n');
    fprintf('선형 오차:\n');
    fprintf('  RMS: %.4f\n', error_analysis.rms_linear);
    fprintf('  최대: %.4f\n', error_analysis.max_linear);
    fprintf('\ndB 오차 (메인 로브, >-3 dB):\n');
    fprintf('  RMS: %.2f dB\n', error_analysis.rms_dB_main_lobe);
    fprintf('  최대: %.2f dB\n', error_analysis.max_dB_main_lobe);
    fprintf('\ndB 오차 (사이드 로브, -3 ~ -20 dB):\n');
    fprintf('  RMS: %.2f dB\n', error_analysis.rms_dB_side_lobe);
    fprintf('  최대: %.2f dB\n', error_analysis.max_dB_side_lobe);
    fprintf('\n위상 오차 (메인 로브):\n');
    fprintf('  RMS: %.2f°\n', error_analysis.rms_phase_deg);
    fprintf('  최대: %.2f°\n', error_analysis.max_phase_deg);
    fprintf('\n종합 지표:\n');
    fprintf('  상관 계수: %.4f\n', error_analysis.correlation);
    fprintf('  EMFE: %.2f dB\n', error_analysis.emfe);
    fprintf('================================================================================\n');
end

function data_ff_interp = interpolateFFData(data_ff, theta_new, phi_new)
    % Far-Field 데이터 보간
    %
    % 입력:
    %   data_ff   - 원본 Far-Field 데이터
    %   theta_new - 새로운 theta 좌표
    %   phi_new   - 새로운 phi 좌표
    %
    % 출력:
    %   data_ff_interp - 보간된 Far-Field 데이터
    
    % 원본 데이터 그리드
    theta_orig = unique(data_ff.theta);
    phi_orig = unique(data_ff.phi);
    
    n_theta_orig = length(theta_orig);
    n_phi_orig = length(phi_orig);
    
    % 2D 배열로 재구성
    E_theta_2D = reshape(data_ff.E_theta, n_theta_orig, n_phi_orig);
    E_phi_2D = reshape(data_ff.E_phi, n_theta_orig, n_phi_orig);
    
    % 새로운 그리드
    theta_new_unique = unique(theta_new);
    phi_new_unique = unique(phi_new);
    
    [PHI_new, THETA_new] = meshgrid(phi_new_unique, theta_new_unique);
    
    % 보간 (복소수이므로 실수부와 허수부를 따로 처리)
    E_theta_real_interp = interp2(phi_orig, theta_orig, real(E_theta_2D), PHI_new, THETA_new, 'spline');
    E_theta_imag_interp = interp2(phi_orig, theta_orig, imag(E_theta_2D), PHI_new, THETA_new, 'spline');
    E_theta_interp = E_theta_real_interp + 1j * E_theta_imag_interp;
    
    E_phi_real_interp = interp2(phi_orig, theta_orig, real(E_phi_2D), PHI_new, THETA_new, 'spline');
    E_phi_imag_interp = interp2(phi_orig, theta_orig, imag(E_phi_2D), PHI_new, THETA_new, 'spline');
    E_phi_interp = E_phi_real_interp + 1j * E_phi_imag_interp;
    
    % 출력 구조체 생성
    data_ff_interp = struct();
    data_ff_interp.theta = THETA_new(:);
    data_ff_interp.phi = PHI_new(:);
    data_ff_interp.E_theta = E_theta_interp(:);
    data_ff_interp.E_phi = E_phi_interp(:);
    
    if isfield(data_ff, 'frequency')
        data_ff_interp.frequency = data_ff.frequency;
    end
end

function plotErrorAnalysis(data_ff_reference, data_ff_test, error_analysis)
    % 오차 분석 결과 시각화
    %
    % 입력:
    %   data_ff_reference - 기준 Far-Field 데이터
    %   data_ff_test      - 테스트 Far-Field 데이터
    %   error_analysis    - analyzeTransformationError 함수의 출력
    
    figure('Position', [100, 100, 1400, 900]);
    
    % 동일한 그리드로 보간
    if length(data_ff_reference.theta) ~= length(data_ff_test.theta)
        data_ff_test_interp = interpolateFFData(data_ff_test, ...
                                                 data_ff_reference.theta, ...
                                                 data_ff_reference.phi);
    else
        data_ff_test_interp = data_ff_test;
    end
    
    % 총 전계 계산
    E_ref = sqrt(abs(data_ff_reference.E_theta).^2 + abs(data_ff_reference.E_phi).^2);
    E_test = sqrt(abs(data_ff_test_interp.E_theta).^2 + abs(data_ff_test_interp.E_phi).^2);
    
    E_ref_dB = 20 * log10(E_ref / max(E_ref) + eps);
    E_test_dB = 20 * log10(E_test / max(E_test) + eps);
    
    error_dB = E_test_dB - E_ref_dB;
    
    % E-plane 비교
    subplot(2, 3, 1);
    tol = 0.02;
    idx_E = abs(data_ff_reference.phi) < tol;
    
    theta_E = data_ff_reference.theta(idx_E) * 180 / pi;
    
    plot(theta_E, E_ref_dB(idx_E), 'b-', 'LineWidth', 2, 'DisplayName', 'Reference');
    hold on;
    plot(theta_E, E_test_dB(idx_E), 'r--', 'LineWidth', 2, 'DisplayName', 'NF2FF');
    hold off;
    
    xlabel('Theta (degrees)');
    ylabel('Normalized Pattern (dB)');
    title('E-plane Pattern Comparison');
    legend('Location', 'best');
    xlim([0, 180]);
    ylim([-40, 0]);
    grid on;
    
    % H-plane 비교
    subplot(2, 3, 2);
    idx_H = abs(data_ff_reference.phi - pi/2) < tol;
    
    theta_H = data_ff_reference.theta(idx_H) * 180 / pi;
    
    plot(theta_H, E_ref_dB(idx_H), 'b-', 'LineWidth', 2, 'DisplayName', 'Reference');
    hold on;
    plot(theta_H, E_test_dB(idx_H), 'r--', 'LineWidth', 2, 'DisplayName', 'NF2FF');
    hold off;
    
    xlabel('Theta (degrees)');
    ylabel('Normalized Pattern (dB)');
    title('H-plane Pattern Comparison');
    legend('Location', 'best');
    xlim([0, 180]);
    ylim([-40, 0]);
    grid on;
    
    % E-plane 오차
    subplot(2, 3, 4);
    plot(theta_E, error_dB(idx_E), 'k-', 'LineWidth', 1.5);
    
    xlabel('Theta (degrees)');
    ylabel('Error (dB)');
    title('E-plane Error');
    xlim([0, 180]);
    grid on;
    
    % 오차 경계선 표시
    hold on;
    yline(1, 'r--', 'LineWidth', 1);
    yline(-1, 'r--', 'LineWidth', 1);
    yline(3, 'r:', 'LineWidth', 1);
    yline(-3, 'r:', 'LineWidth', 1);
    hold off;
    
    % H-plane 오차
    subplot(2, 3, 5);
    plot(theta_H, error_dB(idx_H), 'k-', 'LineWidth', 1.5);
    
    xlabel('Theta (degrees)');
    ylabel('Error (dB)');
    title('H-plane Error');
    xlim([0, 180]);
    grid on;
    
    hold on;
    yline(1, 'r--', 'LineWidth', 1);
    yline(-1, 'r--', 'LineWidth', 1);
    yline(3, 'r:', 'LineWidth', 1);
    yline(-3, 'r:', 'LineWidth', 1);
    hold off;
    
    % 오차 통계 표시
    subplot(2, 3, 3);
    axis off;
    
    stats_text = {
        sprintf('\\bf오차 분석 결과\\rm'), ...
        '', ...
        sprintf('\\bf선형 오차:\\rm'), ...
        sprintf('  RMS: %.4f', error_analysis.rms_linear), ...
        sprintf('  최대: %.4f', error_analysis.max_linear), ...
        '', ...
        sprintf('\\bfdB 오차 (메인 로브):\\rm'), ...
        sprintf('  RMS: %.2f dB', error_analysis.rms_dB_main_lobe), ...
        sprintf('  최대: %.2f dB', error_analysis.max_dB_main_lobe), ...
        '', ...
        sprintf('\\bfdB 오차 (사이드 로브):\\rm'), ...
        sprintf('  RMS: %.2f dB', error_analysis.rms_dB_side_lobe), ...
        sprintf('  최대: %.2f dB', error_analysis.max_dB_side_lobe), ...
        '', ...
        sprintf('\\bf위상 오차:\\rm'), ...
        sprintf('  RMS: %.2f°', error_analysis.rms_phase_deg), ...
        sprintf('  최대: %.2f°', error_analysis.max_phase_deg), ...
        '', ...
        sprintf('\\bf종합 지표:\\rm'), ...
        sprintf('  상관 계수: %.4f', error_analysis.correlation), ...
        sprintf('  EMFE: %.2f dB', error_analysis.emfe)
    };
    
    text(0.1, 0.9, stats_text, 'FontSize', 10, 'VerticalAlignment', 'top', ...
         'FontName', 'FixedWidth', 'Interpreter', 'tex');
    
    % 오차 히스토그램
    subplot(2, 3, 6);
    
    valid_idx = E_ref_dB > -30;
    histogram(error_dB(valid_idx), 50, 'Normalization', 'probability', ...
              'FaceColor', [0.3, 0.5, 0.8], 'EdgeColor', 'none');
    
    xlabel('Error (dB)');
    ylabel('Probability');
    title('Error Distribution (Pattern > -30 dB)');
    grid on;
    
    % 가우시안 피팅
    hold on;
    x_fit = linspace(min(error_dB(valid_idx)), max(error_dB(valid_idx)), 100);
    mu = mean(error_dB(valid_idx));
    sigma = std(error_dB(valid_idx));
    y_fit = (1 / (sigma * sqrt(2 * pi))) * exp(-0.5 * ((x_fit - mu) / sigma).^2);
    y_fit = y_fit / max(y_fit) * max(histcounts(error_dB(valid_idx), 50, 'Normalization', 'probability'));
    plot(x_fit, y_fit, 'r-', 'LineWidth', 2);
    hold off;
    
    legend('Histogram', sprintf('Gaussian (\\mu=%.2f, \\sigma=%.2f)', mu, sigma), 'Location', 'best');
    
    sgtitle('NF2FF Transformation Error Analysis');
end

%% 프로브 보정 함수
function data_nf_corrected = applyProbeCorrection(data_nf, probe_pattern, params)
    % 프로브 보정 적용
    %
    % 입력:
    %   data_nf       - Near-Field 데이터 구조체
    %   probe_pattern - 프로브 패턴 구조체
    %   params        - 파라미터 구조체
    %
    % 출력:
    %   data_nf_corrected - 보정된 Near-Field 데이터
    
    fprintf('프로브 보정 적용 중...\n');
    
    % 물리 상수
    c = 3e8;
    lambda = c / params.frequency;
    k = 2 * pi / lambda;
    
    data_nf_corrected = data_nf;
    
    % 복소 전계 추출
    if size(data_nf.E, 2) >= 2
        E_z_complex = data_nf.E(:, 1) .* exp(1j * data_nf.E(:, 2));
    else
        E_z_complex = data_nf.E(:, 1);
    end
    
    % 프로브 패턴 모드 계수 계산
    % 원통형 모드 전개에서 프로브 응답 함수
    
    % 고유 좌표
    phi_unique = unique(data_nf.phi);
    z_unique = unique(data_nf.z);
    n_phi = length(phi_unique);
    n_z = length(z_unique);
    
    % 2D 배열로 재구성
    E_2D = reshape(E_z_complex, n_z, n_phi);
    
    % FFT를 이용한 모드 전개
    E_modes = fft2(E_2D);
    
    % 프로브 보정 계수 계산
    probe_correction = calculateProbeResponse(probe_pattern, params, n_phi, n_z);
    
    % 보정 적용
    E_modes_corrected = E_modes ./ (probe_correction + eps);
    
    % 역 FFT
    E_2D_corrected = ifft2(E_modes_corrected);
    
    % 결과 저장
    E_z_corrected = E_2D_corrected(:);
    data_nf_corrected.E = [abs(E_z_corrected), angle(E_z_corrected)];
    
    fprintf('프로브 보정 완료\n');
end

function probe_response = calculateProbeResponse(probe_pattern, params, n_phi, n_z)
    % 프로브 응답 함수 계산
    %
    % 입력:
    %   probe_pattern - 프로브 패턴 구조체
    %   params        - 파라미터 구조체
    %   n_phi, n_z    - 모드 수
    %
    % 출력:
    %   probe_response - 프로브 응답 행렬
    
    c = 3e8;
    lambda = c / params.frequency;
    k = 2 * pi / lambda;
    
    % 모드 인덱스
    m = ifftshift(-floor(n_phi/2):ceil(n_phi/2)-1);
    
    % z 방향 스펙트럼 변수
    delta_z = params.z_range(2) - params.z_range(1);
    kz = 2 * pi * ifftshift(-floor(n_z/2):ceil(n_z/2)-1) / delta_z;
    
    [M, KZ] = meshgrid(m, kz);
    
    % 전파 상수
    kr_sq = k^2 - KZ.^2;
    kr = sqrt(abs(kr_sq));
    
    % 프로브 응답 (이상적인 다이폴 프로브 가정)
    if isfield(probe_pattern, 'type')
        switch lower(probe_pattern.type)
            case 'ideal'
                % 이상적인 프로브 (무지향성)
                probe_response = ones(n_z, n_phi);
                
            case 'dipole'
                % 다이폴 프로브
                % 패턴: sin(theta)
                theta_eff = atan2(kr, KZ);
                probe_response = sin(abs(theta_eff)) + eps;
                
            case 'open_waveguide'
                % 개방 도파관 프로브
                % 코사인 테이퍼
                theta_eff = atan2(kr, abs(KZ) + eps);
                probe_response = cos(theta_eff).^1.5 + eps;
                
            case 'horn'
                % 혼 안테나 프로브
                theta_eff = atan2(kr, abs(KZ) + eps);
                
                % 혼 애퍼처 크기
                if isfield(probe_pattern, 'aperture_width')
                    a = probe_pattern.aperture_width;
                else
                    a = lambda;
                end
                
                if isfield(probe_pattern, 'aperture_height')
                    b = probe_pattern.aperture_height;
                else
                    b = 0.5 * lambda;
                end
                
                % 패턴 계산
                u = k * a / 2 * sin(theta_eff);
                pattern_E = sinc(u / pi);
                
                v = k * b / 2 * sin(theta_eff);
                pattern_H = cos(v) ./ (1 - (2 * v / pi).^2 + eps);
                pattern_H(abs(v) < 0.01) = 1;
                
                probe_response = abs(pattern_E .* pattern_H) .* cos(theta_eff) + eps;
                
            case 'custom'
                % 사용자 정의 프로브 패턴
                if isfield(probe_pattern, 'response_function')
                    theta_eff = atan2(kr, abs(KZ) + eps);
                    probe_response = probe_pattern.response_function(theta_eff, M);
                else
                    probe_response = ones(n_z, n_phi);
                end
                
            otherwise
                warning('알 수 없는 프로브 유형. 이상적인 프로브로 가정합니다.');
                probe_response = ones(n_z, n_phi);
        end
    else
        % 측정된 프로브 패턴 데이터 사용
        if isfield(probe_pattern, 'theta') && isfield(probe_pattern, 'E')
            % 프로브 패턴 보간
            theta_probe = probe_pattern.theta;
            E_probe = probe_pattern.E;
            
            theta_eff = atan2(kr, abs(KZ) + eps);
            probe_response = interp1(theta_probe, abs(E_probe), abs(theta_eff(:)), 'linear', 'extrap');
            probe_response = reshape(probe_response, n_z, n_phi) + eps;
        else
            probe_response = ones(n_z, n_phi);
        end
    end
    
    % 에바네센트 모드 필터링
    evanescent_idx = kr_sq < 0;
    probe_response(evanescent_idx) = probe_response(evanescent_idx) * 0.01;
end

function probe_pattern = loadProbePattern(filename)
    % 프로브 패턴 데이터 로드
    %
    % 입력:
    %   filename - 프로브 패턴 파일 경로
    %
    % 출력:
    %   probe_pattern - 프로브 패턴 구조체
    
    fprintf('프로브 패턴 로드 중: %s\n', filename);
    
    [~, ~, ext] = fileparts(filename);
    
    probe_pattern = struct();
    
    switch lower(ext)
        case '.mat'
            data = load(filename);
            
            if isfield(data, 'probe_pattern')
                probe_pattern = data.probe_pattern;
            else
                % 변수 이름 추정
                vars = fieldnames(data);
                if ismember('theta', vars) && ismember('E', vars)
                    probe_pattern.theta = data.theta;
                    probe_pattern.E = data.E;
                elseif ismember('theta', vars) && ismember('pattern', vars)
                    probe_pattern.theta = data.theta;
                    probe_pattern.E = data.pattern;
                else
                    error('프로브 패턴 데이터를 찾을 수 없습니다.');
                end
            end
            
        case {'.csv', '.txt'}
            data = readmatrix(filename);
            
            if size(data, 2) >= 2
                probe_pattern.theta = data(:, 1) * pi / 180;  % degree to rad
                probe_pattern.E = data(:, 2);
            else
                error('올바른 프로브 패턴 형식이 아닙니다.');
            end
            
        otherwise
            error('지원하지 않는 파일 형식: %s', ext);
    end
    
    % 정규화
    probe_pattern.E = probe_pattern.E / max(abs(probe_pattern.E));
    
    fprintf('프로브 패턴 로드 완료: %d 포인트\n', length(probe_pattern.theta));
end

function probe_pattern = createStandardProbe(probe_type, params)
    % 표준 프로브 패턴 생성
    %
    % 입력:
    %   probe_type - 프로브 유형 ('dipole', 'open_waveguide', 'horn', 'ideal')
    %   params     - 파라미터 구조체
    %
    % 출력:
    %   probe_pattern - 프로브 패턴 구조체
    
    c = 3e8;
    lambda = c / params.frequency;
    k = 2 * pi / lambda;
    
    probe_pattern = struct();
    probe_pattern.type = probe_type;
    
    % 각도 배열
    theta = linspace(0, pi, 181)';
    probe_pattern.theta = theta;
    
    switch lower(probe_type)
        case 'ideal'
            probe_pattern.E = ones(size(theta));
            
        case 'dipole'
            probe_pattern.E = sin(theta);
            
        case 'open_waveguide'
            % WR-90 도파관 가정 (X-band)
            a = 22.86e-3;  % 넓은 면
            b = 10.16e-3;  % 좁은 면
            
            if isfield(params, 'waveguide_a')
                a = params.waveguide_a;
            end
            if isfield(params, 'waveguide_b')
                b = params.waveguide_b;
            end
            
            % E-plane 패턴
            u = k * b / 2 * sin(theta);
            pattern_E = sinc(u / pi);
            
            % H-plane 패턴
            v = k * a / 2 * sin(theta);
            pattern_H = cos(v) ./ (1 - (2 * v / pi).^2 + eps);
            pattern_H(abs(abs(v) - pi/2) < 0.05) = 0.5;
            
            probe_pattern.E = abs(pattern_E .* pattern_H) .* cos(theta);
            probe_pattern.aperture_width = a;
            probe_pattern.aperture_height = b;
            
        case 'horn'
            % 표준 게인 혼 가정
            a = 3 * lambda;  % 애퍼처 너비
            b = 2 * lambda;  % 애퍼처 높이
            
            if isfield(params, 'horn_width')
                a = params.horn_width;
            end
            if isfield(params, 'horn_height')
                b = params.horn_height;
            end
            
            % E-plane 패턴
            u = k * b / 2 * sin(theta);
            pattern_E = sinc(u / pi);
            
            % H-plane 패턴
            v = k * a / 2 * sin(theta);
            pattern_H = cos(v) ./ (1 - (2 * v / pi).^2 + eps);
            pattern_H(abs(abs(v) - pi/2) < 0.05) = 0.5;
            
            probe_pattern.E = abs(pattern_E .* pattern_H) .* cos(theta).^1.5;
            probe_pattern.aperture_width = a;
            probe_pattern.aperture_height = b;
            
        otherwise
            warning('알 수 없는 프로브 유형: %s. 이상적인 프로브 사용.', probe_type);
            probe_pattern.E = ones(size(theta));
            probe_pattern.type = 'ideal';
    end
    
    % 정규화
    probe_pattern.E = probe_pattern.E / max(abs(probe_pattern.E));
    
    fprintf('표준 프로브 패턴 생성 완료: %s\n', probe_type);
end

function plotProbePattern(probe_pattern)
    % 프로브 패턴 시각화
    %
    % 입력:
    %   probe_pattern - 프로브 패턴 구조체
    
    figure('Position', [100, 100, 900, 400]);
    
    theta_deg = probe_pattern.theta * 180 / pi;
    E_dB = 20 * log10(abs(probe_pattern.E) + eps);
    
    % 직교 좌표 플롯
    subplot(1, 2, 1);
    plot(theta_deg, E_dB, 'b-', 'LineWidth', 2);
    
    xlabel('Theta (degrees)');
    ylabel('Normalized Pattern (dB)');
    
    if isfield(probe_pattern, 'type')
        title(sprintf('Probe Pattern - %s', probe_pattern.type));
    else
        title('Probe Pattern');
    end
    
    xlim([0, 180]);
    ylim([-40, 0]);
    grid on;
    
    % 극좌표 플롯
    subplot(1, 2, 2);
    
    E_plot = E_dB + 40;
    E_plot(E_plot < 0) = 0;
    
    polarplot(probe_pattern.theta, E_plot, 'b-', 'LineWidth', 2);
    
    ax = gca;
    ax.ThetaZeroLocation = 'top';
    ax.ThetaDir = 'clockwise';
    ax.ThetaLim = [0, 180];
    ax.RLim = [0, 40];
    
    title('Polar Pattern');
end

%% AUT 위치 오차 보정 함수
function data_nf_corrected = correctPositionErrors(data_nf, position_errors, params)
    % AUT 위치 오차 보정
    %
    % 입력:
    %   data_nf         - Near-Field 데이터 구조체
    %   position_errors - 위치 오차 구조체
    %                     .x_offset - x 방향 오프셋 (m)
    %                     .y_offset - y 방향 오프셋 (m)
    %                     .z_offset - z 방향 오프셋 (m)
    %                     .tilt_x   - x 축 기울기 (rad)
    %                     .tilt_y   - y 축 기울기 (rad)
    %   params          - 파라미터 구조체
    %
    % 출력:
    %   data_nf_corrected - 보정된 Near-Field 데이터
    
    fprintf('위치 오차 보정 적용 중...\n');
    
    c = 3e8;
    lambda = c / params.frequency;
    k = 2 * pi / lambda;
    
    data_nf_corrected = data_nf;
    
    % 기본값 설정
    if ~isfield(position_errors, 'x_offset')
        position_errors.x_offset = 0;
    end
    if ~isfield(position_errors, 'y_offset')
        position_errors.y_offset = 0;
    end
    if ~isfield(position_errors, 'z_offset')
        position_errors.z_offset = 0;
    end
    if ~isfield(position_errors, 'tilt_x')
        position_errors.tilt_x = 0;
    end
    if ~isfield(position_errors, 'tilt_y')
        position_errors.tilt_y = 0;
    end
    
    % 복소 전계 추출
    if size(data_nf.E, 2) >= 2
        E_complex = data_nf.E(:, 1) .* exp(1j * data_nf.E(:, 2));
    else
        E_complex = data_nf.E(:, 1);
    end
    
    n_points = length(data_nf.phi);
    rho = params.scan_radius;
    
    for i = 1:n_points
        phi = data_nf.phi(i);
        z = data_nf.z(i);
        
        % 측정점의 직교 좌표
        x_meas = rho * cos(phi);
        y_meas = rho * sin(phi);
        z_meas = z;
        
        % 오프셋에 의한 경로차
        delta_r_offset = position_errors.x_offset * cos(phi) + ...
                         position_errors.y_offset * sin(phi) + ...
                         position_errors.z_offset * z_meas / sqrt(rho^2 + z_meas^2 + eps);
        
        % 기울기에 의한 경로차
        delta_r_tilt = position_errors.tilt_x * rho * sin(phi) * z_meas / sqrt(rho^2 + z_meas^2 + eps) + ...
                       position_errors.tilt_y * rho * cos(phi) * z_meas / sqrt(rho^2 + z_meas^2 + eps);
        
        % 총 경로차
        delta_r = delta_r_offset + delta_r_tilt;
        
        % 위상 보정
        phase_correction = exp(1j * k * delta_r);
        
        E_complex(i) = E_complex(i) * phase_correction;
    end
    
    % 결과 저장
    data_nf_corrected.E = [abs(E_complex), angle(E_complex)];
    
    fprintf('위치 오차 보정 완료\n');
    fprintf('  X 오프셋: %.3f mm\n', position_errors.x_offset * 1000);
    fprintf('  Y 오프셋: %.3f mm\n', position_errors.y_offset * 1000);
    fprintf('  Z 오프셋: %.3f mm\n', position_errors.z_offset * 1000);
    fprintf('  X 기울기: %.3f deg\n', position_errors.tilt_x * 180 / pi);
    fprintf('  Y 기울기: %.3f deg\n', position_errors.tilt_y * 180 / pi);
end

function position_errors = estimatePositionErrors(data_nf, params)
    % 위치 오차 추정 (대칭성 분석 기반)
    %
    % 입력:
    %   data_nf - Near-Field 데이터 구조체
    %   params  - 파라미터 구조체
    %
    % 출력:
    %   position_errors - 추정된 위치 오차 구조체
    
    fprintf('위치 오차 추정 중...\n');
    
    position_errors = struct();
    
    % 복소 전계 추출
    if size(data_nf.E, 2) >= 2
        E_complex = data_nf.E(:, 1) .* exp(1j * data_nf.E(:, 2));
    else
        E_complex = data_nf.E(:, 1);
    end
    
    % 고유 좌표
    phi_unique = unique(data_nf.phi);
    z_unique = unique(data_nf.z);
    n_phi = length(phi_unique);
    n_z = length(z_unique);
    
    % 2D 배열로 재구성
    E_2D = reshape(E_complex, n_z, n_phi);
    
    % Z = 0 근처에서 phi 방향 대칭성 분석
    [~, z_center_idx] = min(abs(z_unique));
    E_phi_center = E_2D(z_center_idx, :);
    
    % 위상 기울기로 x, y 오프셋 추정
    phase_phi = unwrap(angle(E_phi_center));
    
    % phi에 대한 선형 회귀
    p = polyfit(phi_unique', phase_phi, 1);
    
    c = 3e8;
    lambda = c / params.frequency;
    k = 2 * pi / lambda;
    rho = params.scan_radius;
    
    % 위상 기울기에서 오프셋 추정
    % 대략적인 추정 (정확한 추정은 반복적 최적화 필요)
    position_errors.x_offset = -p(1) * lambda / (4 * pi) * 0.1;
    position_errors.y_offset = 0;
    
    % Z 방향 오프셋 추정 (phi = 0에서 z 방향 위상 분석)
    [~, phi_zero_idx] = min(abs(phi_unique));
    E_z_phi0 = E_2D(:, phi_zero_idx);
    
    phase_z = unwrap(angle(E_z_phi0));
    p_z = polyfit(z_unique', phase_z, 1);
    
    position_errors.z_offset = -p_z(1) * lambda / (4 * pi) * 0.1;
    
    % 기울기 추정 (단순화)
    position_errors.tilt_x = 0;
    position_errors.tilt_y = 0;
    
    fprintf('위치 오차 추정 완료\n');
    fprintf('  추정 X 오프셋: %.3f mm\n', position_errors.x_offset * 1000);
    fprintf('  추정 Y 오프셋: %.3f mm\n', position_errors.y_offset * 1000);
    fprintf('  추정 Z 오프셋: %.3f mm\n', position_errors.z_offset * 1000);
end

%% 케이블 반사 보정 함수
function data_nf_corrected = correctCableReflection(data_nf, cable_params, params)
    % 케이블 반사 보정
    %
    % 입력:
    %   data_nf      - Near-Field 데이터 구조체
    %   cable_params - 케이블 파라미터 구조체
    %                  .length       - 케이블 길이 (m)
    %                  .velocity     - 전파 속도 비율 (0-1)
    %                  .return_loss  - 반사 손실 (dB)
    %   params       - 파라미터 구조체
    %
    % 출력:
    %   data_nf_corrected - 보정된 Near-Field 데이터
    
    fprintf('케이블 반사 보정 적용 중...\n');
    
    c = 3e8;
    lambda = c / params.frequency;
    k = 2 * pi / lambda;
    
    % 기본값 설정
    if ~isfield(cable_params, 'velocity')
        cable_params.velocity = 0.7;  % 일반적인 동축 케이블
    end
    if ~isfield(cable_params, 'return_loss')
        cable_params.return_loss = 20;  % 20 dB 반사 손실
    end
    
    data_nf_corrected = data_nf;
    
    % 반사 계수
    gamma = 10^(-cable_params.return_loss / 20);
    
    % 케이블 내 파장
    lambda_cable = lambda * cable_params.velocity;
    k_cable = 2 * pi / lambda_cable;
    
    % 왕복 위상
    phase_roundtrip = 2 * k_cable * cable_params.length;
    
    % 복소 전계 추출
    if size(data_nf.E, 2) >= 2
        E_complex = data_nf.E(:, 1) .* exp(1j * data_nf.E(:, 2));
    else
        E_complex = data_nf.E(:, 1);
    end
    
    % 반사 성분 제거
    % E_measured = E_direct + E_reflection
    % E_reflection = gamma * E_direct * exp(-j * phase_roundtrip)
    % E_direct = E_measured / (1 + gamma * exp(-j * phase_roundtrip))
    
    correction_factor = 1 ./ (1 + gamma * exp(-1j * phase_roundtrip));
    E_corrected = E_complex * correction_factor;
    
    % 결과 저장
    data_nf_corrected.E = [abs(E_corrected), angle(E_corrected)];
    
    fprintf('케이블 반사 보정 완료\n');
    fprintf('  케이블 길이: %.2f m\n', cable_params.length);
    fprintf('  속도 비율: %.2f\n', cable_params.velocity);
    fprintf('  반사 손실: %.1f dB\n', cable_params.return_loss);
    fprintf('  반사 계수: %.4f\n', gamma);
end

%% 드리프트 보정 함수
function data_nf_corrected = correctDrift(data_nf, reference_data)
    % 시스템 드리프트 보정
    %
    % 입력:
    %   data_nf        - Near-Field 데이터 구조체
    %   reference_data - 기준점 참조 데이터 구조체
    %                    .time      - 측정 시간 배열
    %                    .amplitude - 진폭 드리프트
    %                    .phase     - 위상 드리프트
    %
    % 출력:
    %   data_nf_corrected - 보정된 Near-Field 데이터
    
    fprintf('드리프트 보정 적용 중...\n');
    
    data_nf_corrected = data_nf;
    
    n_points = length(data_nf.phi);
    
    % 측정 시간 추정 (데이터에 없는 경우)
    if isfield(data_nf, 'time')
        meas_time = data_nf.time;
    else
        % 균등한 시간 간격 가정
        meas_time = linspace(reference_data.time(1), reference_data.time(end), n_points)';
    end
    
    % 드리프트 보간
    amp_drift = interp1(reference_data.time, reference_data.amplitude, meas_time, 'linear', 'extrap');
    phase_drift = interp1(reference_data.time, reference_data.phase, meas_time, 'linear', 'extrap');
    
    % 드리프트 정규화 (첫 번째 측정점 기준)
    amp_drift_norm = amp_drift / amp_drift(1);
    phase_drift_norm = phase_drift - phase_drift(1);
    
    % 복소 전계 추출
    if size(data_nf.E, 2) >= 2
        E_complex = data_nf.E(:, 1) .* exp(1j * data_nf.E(:, 2));
    else
        E_complex = data_nf.E(:, 1);
    end
    
    % 보정 적용
    E_corrected = E_complex ./ amp_drift_norm .* exp(-1j * phase_drift_norm);
    
    % 결과 저장
    data_nf_corrected.E = [abs(E_corrected), angle(E_corrected)];
    
    % 통계 출력
    fprintf('드리프트 보정 완료\n');
    fprintf('  진폭 드리프트 범위: %.2f ~ %.2f (정규화)\n', min(amp_drift_norm), max(amp_drift_norm));
    fprintf('  위상 드리프트 범위: %.2f ~ %.2f deg\n', ...
            min(phase_drift_norm) * 180 / pi, max(phase_drift_norm) * 180 / pi);
end

function reference_data = measureDriftReference(measurement_func, interval, duration)
    % 드리프트 측정용 기준점 데이터 수집
    %
    % 입력:
    %   measurement_func - 측정 함수 핸들 (복소 값 반환)
    %   interval         - 측정 간격 (초)
    %   duration         - 총 측정 시간 (초)
    %
    % 출력:
    %   reference_data - 기준점 측정 데이터 구조체
    
    fprintf('드리프트 기준점 측정 시작\n');
    fprintf('  측정 간격: %.1f 초\n', interval);
    fprintf('  총 시간: %.1f 초\n', duration);
    
    n_measurements = ceil(duration / interval) + 1;
    
    reference_data = struct();
    reference_data.time = zeros(n_measurements, 1);
    reference_data.amplitude = zeros(n_measurements, 1);
    reference_data.phase = zeros(n_measurements, 1);
    reference_data.complex_value = zeros(n_measurements, 1);
    
    start_time = tic;
    
    for i = 1:n_measurements
        % 측정
        complex_value = measurement_func();
        
        reference_data.time(i) = toc(start_time);
        reference_data.complex_value(i) = complex_value;
        reference_data.amplitude(i) = abs(complex_value);
        reference_data.phase(i) = angle(complex_value);
        
        fprintf('  [%d/%d] t=%.1f s, Amp=%.4f, Phase=%.2f deg\n', ...
                i, n_measurements, reference_data.time(i), ...
                reference_data.amplitude(i), reference_data.phase(i) * 180 / pi);
        
        if i < n_measurements
            pause(interval);
        end
    end
    
    % 위상 언랩
    reference_data.phase = unwrap(reference_data.phase);
    
    fprintf('드리프트 기준점 측정 완료\n');
end

%% 유틸리티 함수들
function result = sinc(x)
    % sinc 함수 (sin(x)/x, x=0에서 1)
    result = ones(size(x));
    idx = x ~= 0;
    result(idx) = sin(x(idx)) ./ x(idx);
end

function angle_wrapped = wrapToPi(angle)
    % 각도를 -pi ~ pi 범위로 래핑
    angle_wrapped = mod(angle + pi, 2*pi) - pi;
end

function angle_wrapped = wrapTo2Pi(angle)
    % 각도를 0 ~ 2*pi 범위로 래핑
    angle_wrapped = mod(angle, 2*pi);
end

function printSeparator(char, width)
    % 구분선 출력
    if nargin < 1
        char = '=';
    end
    if nargin < 2
        width = 80;
    end
    fprintf('%s\n', repmat(char, 1, width));
end

function printHeader(title)
    % 섹션 헤더 출력
    printSeparator('=');
    fprintf('  %s\n', upper(title));
    printSeparator('=');
end

function printSubHeader(title)
    % 서브섹션 헤더 출력
    printSeparator('-', 60);
    fprintf('  %s\n', title);
    printSeparator('-', 60);
end

%% GUI 기반 분석 도구
function launchNF2FFGui()
    % NF2FF 분석 GUI 실행
    
    % 메인 윈도우 생성
    fig = figure('Name', 'Cylindrical NF2FF Analysis Tool', ...
                 'NumberTitle', 'off', ...
                 'Position', [100, 100, 1200, 800], ...
                 'MenuBar', 'none', ...
                 'ToolBar', 'none', ...
                 'Resize', 'on');
    
    % 데이터 저장용 구조체
    app_data = struct();
    app_data.data_nf = [];
    app_data.data_ff = [];
    app_data.params = getDefaultParams();
    
    guidata(fig, app_data);
    
    % 메뉴 생성
    menu_file = uimenu(fig, 'Label', 'File');
    uimenu(menu_file, 'Label', 'Load NF Data...', 'Callback', @loadDataCallback);
    uimenu(menu_file, 'Label', 'Save FF Data...', 'Callback', @saveDataCallback);
    uimenu(menu_file, 'Label', 'Export Report...', 'Separator', 'on', 'Callback', @exportReportCallback);
    uimenu(menu_file, 'Label', 'Exit', 'Separator', 'on', 'Callback', @(~,~) close(fig));
    
    menu_process = uimenu(fig, 'Label', 'Process');
    uimenu(menu_process, 'Label', 'Run NF2FF Transform', 'Callback', @runTransformCallback);
    uimenu(menu_process, 'Label', 'Apply Probe Correction', 'Callback', @probeCorrectCallback);
    uimenu(menu_process, 'Label', 'Apply Position Correction', 'Callback', @positionCorrectCallback);
    
    menu_view = uimenu(fig, 'Label', 'View');
    uimenu(menu_view, 'Label', '3D Pattern', 'Callback', @view3DCallback);
    uimenu(menu_view, 'Label', '2D Pattern Cuts', 'Callback', @view2DCallback);
    uimenu(menu_view, 'Label', 'Near-Field Data', 'Callback', @viewNFCallback);
    
    menu_help = uimenu(fig, 'Label', 'Help');
    uimenu(menu_help, 'Label', 'User Guide', 'Callback', @showHelpCallback);
    uimenu(menu_help, 'Label', 'About', 'Callback', @showAboutCallback);
    
    % 좌측 패널 - 파라미터 설정
    panel_params = uipanel(fig, 'Title', 'Parameters', ...
                           'Position', [0.01, 0.01, 0.25, 0.98]);
    
    % 주파수 입력
    uicontrol(panel_params, 'Style', 'text', 'String', 'Frequency (GHz):', ...
              'Units', 'normalized', 'Position', [0.05, 0.92, 0.5, 0.04], ...
              'HorizontalAlignment', 'left');
    h_freq = uicontrol(panel_params, 'Style', 'edit', 'String', '10', ...
                       'Units', 'normalized', 'Position', [0.55, 0.92, 0.4, 0.04], ...
                       'Tag', 'edit_freq');
    
    % 스캔 반경 입력
    uicontrol(panel_params, 'Style', 'text', 'String', 'Scan Radius (m):', ...
              'Units', 'normalized', 'Position', [0.05, 0.86, 0.5, 0.04], ...
              'HorizontalAlignment', 'left');
    h_radius = uicontrol(panel_params, 'Style', 'edit', 'String', '1.0', ...
                         'Units', 'normalized', 'Position', [0.55, 0.86, 0.4, 0.04], ...
                         'Tag', 'edit_radius');
    
    % Z 범위 입력
    uicontrol(panel_params, 'Style', 'text', 'String', 'Z Min (m):', ...
              'Units', 'normalized', 'Position', [0.05, 0.80, 0.5, 0.04], ...
              'HorizontalAlignment', 'left');
    h_zmin = uicontrol(panel_params, 'Style', 'edit', 'String', '-0.5', ...
                       'Units', 'normalized', 'Position', [0.55, 0.80, 0.4, 0.04], ...
                       'Tag', 'edit_zmin');
    
    uicontrol(panel_params, 'Style', 'text', 'String', 'Z Max (m):', ...
              'Units', 'normalized', 'Position', [0.05, 0.74, 0.5, 0.04], ...
              'HorizontalAlignment', 'left');
    h_zmax = uicontrol(panel_params, 'Style', 'edit', 'String', '0.5', ...
                       'Units', 'normalized', 'Position', [0.55, 0.74, 0.4, 0.04], ...
                       'Tag', 'edit_zmax');
    
    % 제로 패딩 계수
    uicontrol(panel_params, 'Style', 'text', 'String', 'Zero Padding:', ...
              'Units', 'normalized', 'Position', [0.05, 0.68, 0.5, 0.04], ...
              'HorizontalAlignment', 'left');
    h_zeropad = uicontrol(panel_params, 'Style', 'popupmenu', ...
                          'String', {'1x', '2x', '4x', '8x'}, ...
                          'Value', 2, ...
                          'Units', 'normalized', 'Position', [0.55, 0.68, 0.4, 0.04], ...
                          'Tag', 'popup_zeropad');
    
    % 윈도우 함수
    uicontrol(panel_params, 'Style', 'text', 'String', 'Window Function:', ...
              'Units', 'normalized', 'Position', [0.05, 0.62, 0.5, 0.04], ...
              'HorizontalAlignment', 'left');
    h_window = uicontrol(panel_params, 'Style', 'popupmenu', ...
                         'String', {'None', 'Hanning', 'Hamming', 'Blackman', 'Kaiser'}, ...
                         'Value', 1, ...
                         'Units', 'normalized', 'Position', [0.55, 0.62, 0.4, 0.04], ...
                         'Tag', 'popup_window');
    
    % 프로브 유형
    uicontrol(panel_params, 'Style', 'text', 'String', 'Probe Type:', ...
              'Units', 'normalized', 'Position', [0.05, 0.56, 0.5, 0.04], ...
              'HorizontalAlignment', 'left');
    h_probe = uicontrol(panel_params, 'Style', 'popupmenu', ...
                        'String', {'Ideal', 'Dipole', 'Open Waveguide', 'Horn'}, ...
                        'Value', 1, ...
                        'Units', 'normalized', 'Position', [0.55, 0.56, 0.4, 0.04], ...
                        'Tag', 'popup_probe');
    
    % 구분선
    uicontrol(panel_params, 'Style', 'text', 'String', '─────────────────────', ...
              'Units', 'normalized', 'Position', [0.05, 0.50, 0.9, 0.03]);
    
    % 결과 표시 영역
    uicontrol(panel_params, 'Style', 'text', 'String', 'Results:', ...
              'Units', 'normalized', 'Position', [0.05, 0.45, 0.9, 0.04], ...
              'HorizontalAlignment', 'left', 'FontWeight', 'bold');
    
    h_results = uicontrol(panel_params, 'Style', 'listbox', ...
                          'String', {'No data loaded'}, ...
                          'Units', 'normalized', 'Position', [0.05, 0.15, 0.9, 0.30], ...
                          'Tag', 'list_results', ...
                          'FontName', 'FixedWidth');
    
    % 실행 버튼
    uicontrol(panel_params, 'Style', 'pushbutton', 'String', 'Load Data', ...
              'Units', 'normalized', 'Position', [0.05, 0.08, 0.42, 0.05], ...
              'Callback', @loadDataCallback);
    
    uicontrol(panel_params, 'Style', 'pushbutton', 'String', 'Run Transform', ...
              'Units', 'normalized', 'Position', [0.53, 0.08, 0.42, 0.05], ...
              'Callback', @runTransformCallback, ...
              'BackgroundColor', [0.3, 0.6, 0.3], ...
              'ForegroundColor', 'white');
    
    uicontrol(panel_params, 'Style', 'pushbutton', 'String', 'Export Report', ...
              'Units', 'normalized', 'Position', [0.05, 0.02, 0.9, 0.05], ...
              'Callback', @exportReportCallback);
    
    % 우측 패널 - 플롯 영역
    panel_plot = uipanel(fig, 'Title', 'Visualization', ...
                         'Position', [0.27, 0.01, 0.72, 0.98]);
    
    % 탭 그룹 생성
    tabgroup = uitabgroup(panel_plot, 'Position', [0, 0, 1, 1]);
    
    tab_nf = uitab(tabgroup, 'Title', 'Near-Field');
    ax_nf = axes(tab_nf, 'Position', [0.1, 0.1, 0.85, 0.85]);
    title(ax_nf, 'Near-Field Data');
    
    tab_3d = uitab(tabgroup, 'Title', '3D Pattern');
    ax_3d = axes(tab_3d, 'Position', [0.1, 0.1, 0.85, 0.85]);
    title(ax_3d, '3D Far-Field Pattern');
    
    tab_2d = uitab(tabgroup, 'Title', '2D Cuts');
    ax_2d_E = axes(tab_2d, 'Position', [0.08, 0.55, 0.4, 0.4]);
    title(ax_2d_E, 'E-plane');
    ax_2d_H = axes(tab_2d, 'Position', [0.55, 0.55, 0.4, 0.4]);
    title(ax_2d_H, 'H-plane');
    ax_2d_polar = axes(tab_2d, 'Position', [0.25, 0.05, 0.5, 0.45]);
    
    tab_compare = uitab(tabgroup, 'Title', 'Comparison');
    ax_compare = axes(tab_compare, 'Position', [0.1, 0.1, 0.85, 0.85]);
    title(ax_compare, 'Pattern Comparison');
    
    % 핸들 저장
    handles = struct();
    handles.fig = fig;
    handles.panel_params = panel_params;
    handles.panel_plot = panel_plot;
    handles.h_freq = h_freq;
    handles.h_radius = h_radius;
    handles.h_zmin = h_zmin;
    handles.h_zmax = h_zmax;
    handles.h_zeropad = h_zeropad;
    handles.h_window = h_window;
    handles.h_probe = h_probe;
    handles.h_results = h_results;
    handles.ax_nf = ax_nf;
    handles.ax_3d = ax_3d;
    handles.ax_2d_E = ax_2d_E;
    handles.ax_2d_H = ax_2d_H;
    handles.ax_2d_polar = ax_2d_polar;
    handles.ax_compare = ax_compare;
    handles.tabgroup = tabgroup;
    
    setappdata(fig, 'handles', handles);
    
    fprintf('NF2FF Analysis GUI 실행됨\n');
end

% GUI 콜백 함수들
function loadDataCallback(hObject, ~)
    fig = ancestor(hObject, 'figure');
    handles = getappdata(fig, 'handles');
    app_data = guidata(fig);
    
    [filename, pathname] = uigetfile({'*.mat;*.csv;*.txt', 'Data Files (*.mat, *.csv, *.txt)'; ...
                                       '*.*', 'All Files (*.*)'}, ...
                                      'Select Near-Field Data File');
    
    if filename == 0
        return;
    end
    
    filepath = fullfile(pathname, filename);
    
    try
        app_data.data_nf = loadNFData(filepath);
        guidata(fig, app_data);
        
        % Near-Field 데이터 플롯
        plotNFDataGUI(handles.ax_nf, app_data.data_nf);
        
        % 결과 리스트 업데이트
        n_points = length(app_data.data_nf.phi);
        phi_range = [min(app_data.data_nf.phi), max(app_data.data_nf.phi)] * 180 / pi;
        z_range = [min(app_data.data_nf.z), max(app_data.data_nf.z)];
        
        results_str = {
            sprintf('File: %s', filename), ...
            sprintf('Points: %d', n_points), ...
            sprintf('Phi: %.1f° ~ %.1f°', phi_range(1), phi_range(2)), ...
            sprintf('Z: %.3f ~ %.3f m', z_range(1), z_range(2)), ...
            '', ...
            'Ready for transformation'
        };
        
        set(handles.h_results, 'String', results_str);
        
        % 파라미터 자동 설정
        set(handles.h_zmin, 'String', sprintf('%.3f', z_range(1)));
        set(handles.h_zmax, 'String', sprintf('%.3f', z_range(2)));
        
        msgbox('Data loaded successfully!', 'Success');
        
    catch ME
        errordlg(sprintf('Error loading  %s', ME.message), 'Error');
    end
end

function saveDataCallback(hObject, ~)
    fig = ancestor(hObject, 'figure');
    app_data = guidata(fig);
    
    if isempty(app_data.data_ff)
        errordlg('No Far-Field data to save. Run transformation first.', 'Error');
        return;
    end
    
    [filename, pathname] = uiputfile({'*.mat', 'MATLAB File (*.mat)'; ...
                                       '*.csv', 'CSV File (*.csv)'}, ...
                                      'Save Far-Field Data');
    
    if filename == 0
        return;
    end
    
    filepath = fullfile(pathname, filename);
    [~, ~, ext] = fileparts(filepath);
    
    try
        switch lower(ext)
            case '.mat'
                saveFFDataToMAT(filepath, app_data.data_ff, app_data.params);
            case '.csv'
                saveFFDataToCSV(filepath, app_data.data_ff);
        end
        
        msgbox('Data saved successfully!', 'Success');
        
    catch ME
        errordlg(sprintf('Error saving data: %s', ME.message), 'Error');
    end
end

function runTransformCallback(hObject, ~)
    fig = ancestor(hObject, 'figure');
    handles = getappdata(fig, 'handles');
    app_data = guidata(fig);
    
    if isempty(app_data.data_nf)
        errordlg('No Near-Field data loaded. Load data first.', 'Error');
        return;
    end
    
    % 파라미터 읽기
    params = struct();
    params.frequency = str2double(get(handles.h_freq, 'String')) * 1e9;
    params.scan_radius = str2double(get(handles.h_radius, 'String'));
    params.z_range = [str2double(get(handles.h_zmin, 'String')), ...
                      str2double(get(handles.h_zmax, 'String'))];
    
    % 제로 패딩
    zeropad_options = [1, 2, 4, 8];
    zeropad_idx = get(handles.h_zeropad, 'Value');
    params.zero_padding = zeropad_options(zeropad_idx);
    
    % 윈도우 함수
    window_options = {'none', 'hanning', 'hamming', 'blackman', 'kaiser'};
    window_idx = get(handles.h_window, 'Value');
    params.window_type = window_options{window_idx};
    
    % 프로브 유형
    probe_options = {'ideal', 'dipole', 'open_waveguide', 'horn'};
    probe_idx = get(handles.h_probe, 'Value');
    params.probe_type = probe_options{probe_idx};
    
    % 진행 표시
    h_wait = waitbar(0, 'Running NF2FF transformation...', 'Name', 'Processing');
    
    try
        % 프로브 보정 (ideal이 아닌 경우)
        data_nf_processed = app_data.data_nf;
        
        if ~strcmp(params.probe_type, 'ideal')
            waitbar(0.2, h_wait, 'Applying probe correction...');
            probe_pattern = createStandardProbe(params.probe_type, params);
            data_nf_processed = applyProbeCorrection(data_nf_processed, probe_pattern, params);
        end
        
        % NF2FF 변환
        waitbar(0.4, h_wait, 'Performing NF2FF transformation...');
        data_ff = cylindricalNF2FF(data_nf_processed, params);
        
        % 안테나 파라미터 계산
        waitbar(0.7, h_wait, 'Calculating antenna parameters...');
        directivity = calculateDirectivity(data_ff);
        [hpbw_E, ~] = calculateBeamwidth(data_ff, 0);
        [hpbw_H, ~] = calculateBeamwidth(data_ff, pi/2);
        [sll_E, ~] = calculateSidelobeLevel(data_ff, 0);
        [sll_H, ~] = calculateSidelobeLevel(data_ff, pi/2);
        
        % 결과 저장
        app_data.data_ff = data_ff;
        app_data.params = params;
        app_data.results = struct();
        app_data.results.directivity = directivity;
        app_data.results.hpbw_E = hpbw_E * 180 / pi;
        app_data.results.hpbw_H = hpbw_H * 180 / pi;
        app_data.results.sll_E = sll_E;
        app_data.results.sll_H = sll_H;
        
        guidata(fig, app_data);
        
        % 플롯 업데이트
        waitbar(0.9, h_wait, 'Updating plots...');
        updateAllPlots(handles, app_data);
        
        % 결과 리스트 업데이트
        results_str = {
            '=== Transformation Complete ===', ...
            '', ...
            sprintf('Frequency: %.4f GHz', params.frequency / 1e9), ...
            sprintf('Scan Radius: %.3f m', params.scan_radius), ...
            '', ...
            '--- Antenna Parameters ---', ...
            sprintf('Directivity: %.2f dBi', directivity), ...
            '', ...
            'E-plane:', ...
            sprintf('  HPBW: %.2f°', hpbw_E * 180 / pi), ...
            sprintf('  SLL: %.2f dB', sll_E), ...
            '', ...
            'H-plane:', ...
            sprintf('  HPBW: %.2f°', hpbw_H * 180 / pi), ...
            sprintf('  SLL: %.2f dB', sll_H)
        };
        
        set(handles.h_results, 'String', results_str);
        
        close(h_wait);
        msgbox('Transformation completed successfully!', 'Success');
        
    catch ME
        close(h_wait);
        errordlg(sprintf('Error during transformation: %s', ME.message), 'Error');
    end
end

function probeCorrectCallback(hObject, ~)
    fig = ancestor(hObject, 'figure');
    handles = getappdata(fig, 'handles');
    app_data = guidata(fig);
    
    if isempty(app_data.data_nf)
        errordlg('No Near-Field data loaded.', 'Error');
        return;
    end
    
    % 프로브 보정 대화상자
    probe_types = {'Ideal', 'Dipole', 'Open Waveguide', 'Horn', 'Custom...'};
    [selection, ok] = listdlg('ListString', probe_types, ...
                               'SelectionMode', 'single', ...
                               'Name', 'Probe Type', ...
                               'PromptString', 'Select probe type:');
    
    if ~ok
        return;
    end
    
    params = app_data.params;
    params.frequency = str2double(get(handles.h_freq, 'String')) * 1e9;
    
    if selection == 5  % Custom
        [filename, pathname] = uigetfile({'*.mat;*.csv', 'Probe Pattern Files'}, ...
                                          'Select Probe Pattern File');
        if filename == 0
            return;
        end
        
        probe_pattern = loadProbePattern(fullfile(pathname, filename));
    else
        probe_type_map = {'ideal', 'dipole', 'open_waveguide', 'horn'};
        probe_pattern = createStandardProbe(probe_type_map{selection}, params);
    end
    
    try
        h_wait = waitbar(0.5, 'Applying probe correction...');
        app_data.data_nf = applyProbeCorrection(app_data.data_nf, probe_pattern, params);
        guidata(fig, app_data);
        
        % 플롯 업데이트
        plotNFDataGUI(handles.ax_nf, app_data.data_nf);
        
        close(h_wait);
        msgbox('Probe correction applied successfully!', 'Success');
        
    catch ME
        close(h_wait);
        errordlg(sprintf('Error: %s', ME.message), 'Error');
    end
end

function positionCorrectCallback(hObject, ~)
    fig = ancestor(hObject, 'figure');
    handles = getappdata(fig, 'handles');
    app_data = guidata(fig);
    
    if isempty(app_data.data_nf)
        errordlg('No Near-Field data loaded.', 'Error');
        return;
    end
    
    % 위치 보정 대화상자
    prompt = {'X Offset (mm):', 'Y Offset (mm):', 'Z Offset (mm):', ...
              'X Tilt (deg):', 'Y Tilt (deg):'};
    dlgtitle = 'Position Error Correction';
    dims = [1 40];
    definput = {'0', '0', '0', '0', '0'};
    
    answer = inputdlg(prompt, dlgtitle, dims, definput);
    
    if isempty(answer)
        return;
    end
    
    position_errors = struct();
    position_errors.x_offset = str2double(answer{1}) / 1000;  % mm to m
    position_errors.y_offset = str2double(answer{2}) / 1000;
    position_errors.z_offset = str2double(answer{3}) / 1000;
    position_errors.tilt_x = str2double(answer{4}) * pi / 180;  % deg to rad
    position_errors.tilt_y = str2double(answer{5}) * pi / 180;
    
    params = app_data.params;
    params.frequency = str2double(get(handles.h_freq, 'String')) * 1e9;
    params.scan_radius = str2double(get(handles.h_radius, 'String'));
    
    try
        h_wait = waitbar(0.5, 'Applying position correction...');
        app_data.data_nf = correctPositionErrors(app_data.data_nf, position_errors, params);
        guidata(fig, app_data);
        
        % 플롯 업데이트
        plotNFDataGUI(handles.ax_nf, app_data.data_nf);
        
        close(h_wait);
        msgbox('Position correction applied successfully!', 'Success');
        
    catch ME
        close(h_wait);
        errordlg(sprintf('Error: %s', ME.message), 'Error');
    end
end

function view3DCallback(hObject, ~)
    fig = ancestor(hObject, 'figure');
    handles = getappdata(fig, 'handles');
    app_data = guidata(fig);
    
    if isempty(app_data.data_ff)
        errordlg('No Far-Field data available. Run transformation first.', 'Error');
        return;
    end
    
    % 3D 탭으로 전환
    handles.tabgroup.SelectedTab = handles.tabgroup.Children(2);
    plot3DPatternGUI(handles.ax_3d, app_data.data_ff);
end

function view2DCallback(hObject, ~)
    fig = ancestor(hObject, 'figure');
    handles = getappdata(fig, 'handles');
    app_data = guidata(fig);
    
    if isempty(app_data.data_ff)
        errordlg('No Far-Field data available. Run transformation first.', 'Error');
        return;
    end
    
    % 2D 탭으로 전환
    handles.tabgroup.SelectedTab = handles.tabgroup.Children(3);
    plot2DCutsGUI(handles, app_data.data_ff);
end

function viewNFCallback(hObject, ~)
    fig = ancestor(hObject, 'figure');
    handles = getappdata(fig, 'handles');
    app_data = guidata(fig);
    
    if isempty(app_data.data_nf)
        errordlg('No Near-Field data loaded.', 'Error');
        return;
    end
    
    % NF 탭으로 전환
    handles.tabgroup.SelectedTab = handles.tabgroup.Children(1);
    plotNFDataGUI(handles.ax_nf, app_data.data_nf);
end

function exportReportCallback(hObject, ~)
    fig = ancestor(hObject, 'figure');
    app_data = guidata(fig);
    
    if isempty(app_data.data_ff)
        errordlg('No data to export. Run transformation first.', 'Error');
        return;
    end
    
    [filename, pathname] = uiputfile({'*.pdf', 'PDF Report (*.pdf)'; ...
                                       '*.html', 'HTML Report (*.html)'}, ...
                                      'Export Report');
    
    if filename == 0
        return;
    end
    
    filepath = fullfile(pathname, filename);
    
    try
        h_wait = waitbar(0, 'Generating report...', 'Name', 'Exporting');
        
        % 리포트 생성
        generateReport(filepath, app_data.data_nf, app_data.data_ff, ...
                       app_data.params, app_data.results);
        
        close(h_wait);
        msgbox(sprintf('Report exported to:\n%s', filepath), 'Success');
        
    catch ME
        close(h_wait);
        errordlg(sprintf('Error exporting report: %s', ME.message), 'Error');
    end
end

function showHelpCallback(~, ~)
    help_text = {
        'Cylindrical NF2FF Analysis Tool', ...
        '================================', ...
        '', ...
        'This tool performs Near-Field to Far-Field transformation', ...
        'for cylindrical scanning geometry.', ...
        '', ...
        'Quick Start:', ...
        '1. Load Near-Field data (File > Load NF Data)', ...
        '2. Set parameters in the left panel', ...
        '3. Click "Run Transform" to perform NF2FF', ...
        '4. View results in different tabs', ...
        '', ...
        'Supported data formats:', ...
        '- MATLAB (.mat)', ...
        '- CSV (.csv)', ...
        '- Text (.txt)', ...
        '', ...
        'For more information, please refer to the documentation.'
    };
    
    msgbox(help_text, 'User Guide', 'help');
end

function showAboutCallback(~, ~)
    about_text = {
        'Cylindrical NF2FF Analysis Tool', ...
        'Version 1.0', ...
        '', ...
        '© 2024', ...
        '', ...
        'Based on cylindrical mode expansion', ...
        'and Fourier transform techniques.', ...
        '', ...
        'For antenna measurement applications.'
    };
    
    msgbox(about_text, 'About', 'help');
end

% GUI 플롯 함수들
function plotNFDataGUI(ax, data_nf)
    % Near-Field 데이터 GUI 플롯
    
    axes(ax);
    cla(ax);
    
    phi_unique = unique(data_nf.phi);
    z_unique = unique(data_nf.z);
    n_phi = length(phi_unique);
    n_z = length(z_unique);
    
    % 진폭 데이터 추출
    if size(data_nf.E, 2) >= 2
        E_amp = data_nf.E(:, 1);
    else
        E_amp = abs(data_nf.E(:, 1));
    end
    
    E_amp_dB = 20 * log10(E_amp / max(E_amp) + eps);
    
    % 2D 배열로 재구성
    E_2D = reshape(E_amp_dB, n_z, n_phi);
    
    % 플롯
    imagesc(ax, phi_unique * 180 / pi, z_unique * 1000, E_2D);
    
    xlabel(ax, 'Phi (degrees)');
    ylabel(ax, 'Z (mm)');
    title(ax, 'Near-Field Amplitude (dB)');
    colorbar(ax);
    colormap(ax, 'jet');
    caxis(ax, [-40, 0]);
    axis(ax, 'xy');
end

function plot3DPatternGUI(ax, data_ff)
    % 3D 패턴 GUI 플롯
    
    axes(ax);
    cla(ax);
    
    theta_unique = unique(data_ff.theta);
    phi_unique = unique(data_ff.phi);
    n_theta = length(theta_unique);
    n_phi = length(phi_unique);
    
    % 총 전계 계산
    E_total = sqrt(abs(data_ff.E_theta).^2 + abs(data_ff.E_phi).^2);
    E_total_dB = 20 * log10(E_total / max(E_total) + eps);
    
    % 2D 배열로 재구성
    E_2D = reshape(E_total_dB, n_theta, n_phi);
    
    % 그리드 생성
    [PHI, THETA] = meshgrid(phi_unique, theta_unique);
    
    % dB 값을 반경으로 변환 (동적 범위 40 dB)
    dynamic_range = 40;
    R = E_2D + dynamic_range;
    R(R < 0) = 0;
    R = R / dynamic_range;
    
    % 구면 좌표를 직교 좌표로 변환
    X = R .* sin(THETA) .* cos(PHI);
    Y = R .* sin(THETA) .* sin(PHI);
    Z = R .* cos(THETA);
    
    % 표면 플롯
    surf(ax, X, Y, Z, E_2D, 'EdgeColor', 'none', 'FaceAlpha', 0.9);
    
    xlabel(ax, 'X');
    ylabel(ax, 'Y');
    zlabel(ax, 'Z');
    title(ax, '3D Far-Field Pattern');
    colorbar(ax);
    colormap(ax, 'jet');
    caxis(ax, [-dynamic_range, 0]);
    axis(ax, 'equal');
    view(ax, 45, 30);
    grid(ax, 'on');
    
    % 조명 추가
    light(ax, 'Position', [1, 1, 1]);
    lighting(ax, 'gouraud');
end

function plot2DCutsGUI(handles, data_ff)
    % 2D 패턴 컷 GUI 플롯
    
    theta_unique = unique(data_ff.theta);
    phi_unique = unique(data_ff.phi);
    n_theta = length(theta_unique);
    n_phi = length(phi_unique);
    
    % 총 전계 계산
    E_total = sqrt(abs(data_ff.E_theta).^2 + abs(data_ff.E_phi).^2);
    E_total_dB = 20 * log10(E_total / max(E_total) + eps);
    
    % 2D 배열로 재구성
    E_2D = reshape(E_total_dB, n_theta, n_phi);
    
    % E-plane (phi = 0)
    axes(handles.ax_2d_E);
    cla(handles.ax_2d_E);
    
    [~, idx_E] = min(abs(phi_unique));
    E_cut_E = E_2D(:, idx_E);
    
    plot(handles.ax_2d_E, theta_unique * 180 / pi, E_cut_E, 'b-', 'LineWidth', 2);
    xlabel(handles.ax_2d_E, 'Theta (degrees)');
    ylabel(handles.ax_2d_E, 'Normalized Pattern (dB)');
    title(handles.ax_2d_E, 'E-plane (φ = 0°)');
    xlim(handles.ax_2d_E, [0, 180]);
    ylim(handles.ax_2d_E, [-40, 0]);
    grid(handles.ax_2d_E, 'on');
    
    % H-plane (phi = 90)
    axes(handles.ax_2d_H);
    cla(handles.ax_2d_H);
    
    [~, idx_H] = min(abs(phi_unique - pi/2));
    E_cut_H = E_2D(:, idx_H);
    
    plot(handles.ax_2d_H, theta_unique * 180 / pi, E_cut_H, 'r-', 'LineWidth', 2);
    xlabel(handles.ax_2d_H, 'Theta (degrees)');
    ylabel(handles.ax_2d_H, 'Normalized Pattern (dB)');
    title(handles.ax_2d_H, 'H-plane (φ = 90°)');
    xlim(handles.ax_2d_H, [0, 180]);
    ylim(handles.ax_2d_H, [-40, 0]);
    grid(handles.ax_2d_H, 'on');
    
    % 극좌표 플롯
    axes(handles.ax_2d_polar);
    cla(handles.ax_2d_polar);
    
    % 양방향 패턴 생성 (theta: 0 ~ 180 -> -180 ~ 180)
    theta_full = [-flip(theta_unique(2:end)); theta_unique];
    E_cut_E_full = [flip(E_cut_E(2:end)); E_cut_E];
    E_cut_H_full = [flip(E_cut_H(2:end)); E_cut_H];
    
    % dB를 선형으로 변환하여 플롯
    E_E_plot = E_cut_E_full + 40;
    E_E_plot(E_E_plot < 0) = 0;
    E_H_plot = E_cut_H_full + 40;
    E_H_plot(E_H_plot < 0) = 0;
    
    polarplot(handles.ax_2d_polar, theta_full, E_E_plot, 'b-', 'LineWidth', 2, 'DisplayName', 'E-plane');
    hold(handles.ax_2d_polar, 'on');
    polarplot(handles.ax_2d_polar, theta_full, E_H_plot, 'r-', 'LineWidth', 2, 'DisplayName', 'H-plane');
    hold(handles.ax_2d_polar, 'off');
    
    handles.ax_2d_polar.ThetaZeroLocation = 'top';
    handles.ax_2d_polar.ThetaDir = 'clockwise';
    handles.ax_2d_polar.RLim = [0, 40];
    
    legend(handles.ax_2d_polar, 'Location', 'best');
    title(handles.ax_2d_polar, 'Polar Pattern');
end

function updateAllPlots(handles, app_data)
    % 모든 플롯 업데이트
    
    if ~isempty(app_data.data_nf)
        plotNFDataGUI(handles.ax_nf, app_data.data_nf);
    end
    
    if ~isempty(app_data.data_ff)
        plot3DPatternGUI(handles.ax_3d, app_data.data_ff);
        plot2DCutsGUI(handles, app_data.data_ff);
    end
end

%% 리포트 생성 함수
function generateReport(filepath, data_nf, data_ff, params, results)
    % 분석 리포트 생성
    %
    % 입력:
    %   filepath - 출력 파일 경로
    %   data_nf  - Near-Field 데이터
    %   data_ff  - Far-Field 데이터
    %   params   - 파라미터 구조체
    %   results  - 결과 구조체
    
    [~, ~, ext] = fileparts(filepath);
    
    switch lower(ext)
        case '.pdf'
            generatePDFReport(filepath, data_nf, data_ff, params, results);
        case '.html'
            generateHTMLReport(filepath, data_nf, data_ff, params, results);
        otherwise
            error('지원하지 않는 리포트 형식: %s', ext);
    end
end

function generatePDFReport(filepath, data_nf, data_ff, params, results)
    % PDF 리포트 생성
    
    % 임시 그림 생성
    fig_temp = figure('Visible', 'off', 'Position', [0, 0, 800, 1100]);
    
    % 제목 페이지
    subplot(4, 2, [1, 2]);
    axis off;
    text(0.5, 0.8, 'Cylindrical NF2FF Analysis Report', ...
         'FontSize', 18, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
    text(0.5, 0.5, sprintf('Frequency: %.4f GHz', params.frequency / 1e9), ...
         'FontSize', 12, 'HorizontalAlignment', 'center');
    text(0.5, 0.35, sprintf('Date: %s', datestr(now, 'yyyy-mm-dd HH:MM:SS')), ...
         'FontSize', 10, 'HorizontalAlignment', 'center');
    
    % 파라미터 요약
    subplot(4, 2, 3);
    axis off;
    param_text = {
        '\bf측정 파라미터\rm', ...
        '', ...
        sprintf('주파수: %.4f GHz', params.frequency / 1e9), ...
        sprintf('파장: %.4f mm', 3e8 / params.frequency * 1000), ...
        sprintf('스캔 반경: %.3f m', params.scan_radius), ...
        sprintf('Z 범위: %.3f ~ %.3f m', params.z_range(1), params.z_range(2))
    };
    text(0.1, 0.9, param_text, 'FontSize', 10, 'VerticalAlignment', 'top', 'Interpreter', 'tex');
    
    % 결과 요약
    subplot(4, 2, 4);
    axis off;
    result_text = {
        '\bf안테나 파라미터\rm', ...
        '', ...
        sprintf('지향성: %.2f dBi', results.directivity), ...
        '', ...
        'E-plane:', ...
        sprintf('  HPBW: %.2f°', results.hpbw_E), ...
        sprintf('  SLL: %.2f dB', results.sll_E), ...
        '', ...
        'H-plane:', ...
        sprintf('  HPBW: %.2f°', results.hpbw_H), ...
        sprintf('  SLL: %.2f dB', results.sll_H)
    };
    text(0.1, 0.9, result_text, 'FontSize', 10, 'VerticalAlignment', 'top', 'Interpreter', 'tex');
    
    % Near-Field 데이터 플롯
    subplot(4, 2, 5);
    phi_unique = unique(data_nf.phi);
    z_unique = unique(data_nf.z);
    n_phi = length(phi_unique);
    n_z = length(z_unique);
    
    if size(data_nf.E, 2) >= 2
        E_amp = data_nf.E(:, 1);
    else
        E_amp = abs(data_nf.E(:, 1));
    end
    E_amp_dB = 20 * log10(E_amp / max(E_amp) + eps);
    E_2D_nf = reshape(E_amp_dB, n_z, n_phi);
    
    imagesc(phi_unique * 180 / pi, z_unique * 1000, E_2D_nf);
    xlabel('Phi (degrees)');
    ylabel('Z (mm)');
    title('Near-Field Amplitude');
    colorbar;
    colormap('jet');
    caxis([-40, 0]);
    axis xy;
    
    % 3D 패턴
    subplot(4, 2, 6);
    theta_unique = unique(data_ff.theta);
    phi_unique_ff = unique(data_ff.phi);
    n_theta = length(theta_unique);
    n_phi_ff = length(phi_unique_ff);
    
    E_total = sqrt(abs(data_ff.E_theta).^2 + abs(data_ff.E_phi).^2);
    E_total_dB = 20 * log10(E_total / max(E_total) + eps);
    E_2D_ff = reshape(E_total_dB, n_theta, n_phi_ff);
    
    [PHI, THETA] = meshgrid(phi_unique_ff, theta_unique);
    R = E_2D_ff + 40;
    R(R < 0) = 0;
    R = R / 40;
    
    X = R .* sin(THETA) .* cos(PHI);
    Y = R .* sin(THETA) .* sin(PHI);
    Z = R .* cos(THETA);
    
    surf(X, Y, Z, E_2D_ff, 'EdgeColor', 'none');
    title('3D Far-Field Pattern');
    axis equal;
    view(45, 30);
    colorbar;
    colormap('jet');
    
    % E-plane 패턴
    subplot(4, 2, 7);
    [~, idx_E] = min(abs(phi_unique_ff));
    E_cut_E = E_2D_ff(:, idx_E);
    
    plot(theta_unique * 180 / pi, E_cut_E, 'b-', 'LineWidth', 2);
    xlabel('Theta (degrees)');
    ylabel('Pattern (dB)');
    title('E-plane Pattern');
    xlim([0, 180]);
    ylim([-40, 0]);
    grid on;
    
    % H-plane 패턴
    subplot(4, 2, 8);
    [~, idx_H] = min(abs(phi_unique_ff - pi/2));
    E_cut_H = E_2D_ff(:, idx_H);
    
    plot(theta_unique * 180 / pi, E_cut_H, 'r-', 'LineWidth', 2);
    xlabel('Theta (degrees)');
    ylabel('Pattern (dB)');
    title('H-plane Pattern');
    xlim([0, 180]);
    ylim([-40, 0]);
    grid on;
    
    % PDF로 저장
    print(fig_temp, filepath, '-dpdf', '-r300', '-fillpage');
    
    close(fig_temp);
    
    fprintf('PDF 리포트 생성 완료: %s\n', filepath);
end

function generateHTMLReport(filepath, data_nf, data_ff, params, results)
    % HTML 리포트 생성
    
    % 이미지 파일 생성
    [folder, name, ~] = fileparts(filepath);
    img_folder = fullfile(folder, [name, '_images']);
    
    if ~exist(img_folder, 'dir')
        mkdir(img_folder);
    end
    
    % Near-Field 이미지 생성
    fig_nf = figure('Visible', 'off', 'Position', [0, 0, 600, 400]);
    phi_unique = unique(data_nf.phi);
    z_unique = unique(data_nf.z);
    n_phi = length(phi_unique);
    n_z = length(z_unique);
    
    if size(data_nf.E, 2) >= 2
        E_amp = data_nf.E(:, 1);
    else
        E_amp = abs(data_nf.E(:, 1));
    end
    E_amp_dB = 20 * log10(E_amp / max(E_amp) + eps);
    E_2D_nf = reshape(E_amp_dB, n_z, n_phi);
    
    imagesc(phi_unique * 180 / pi, z_unique * 1000, E_2D_nf);
    xlabel('Phi (degrees)');
    ylabel('Z (mm)');
    title('Near-Field Amplitude (dB)');
    colorbar;
    colormap('jet');
    caxis([-40, 0]);
    axis xy;
    
    img_nf_path = fullfile(img_folder, 'nearfield.png');
    saveas(fig_nf, img_nf_path);
    close(fig_nf);
    
    % 3D 패턴 이미지 생성
    fig_3d = figure('Visible', 'off', 'Position', [0, 0, 600, 500]);
    theta_unique = unique(data_ff.theta);
    phi_unique_ff = unique(data_ff.phi);
    n_theta = length(theta_unique);
    n_phi_ff = length(phi_unique_ff);
    
    E_total = sqrt(abs(data_ff.E_theta).^2 + abs(data_ff.E_phi).^2);
    E_total_dB = 20 * log10(E_total / max(E_total) + eps);
    E_2D_ff = reshape(E_total_dB, n_theta, n_phi_ff);
    
    [PHI, THETA] = meshgrid(phi_unique_ff, theta_unique);
    R = E_2D_ff + 40;
    R(R < 0) = 0;
    R = R / 40;
    
    X = R .* sin(THETA) .* cos(PHI);
    Y = R .* sin(THETA) .* sin(PHI);
    Z = R .* cos(THETA);
    
    surf(X, Y, Z, E_2D_ff, 'EdgeColor', 'none');
    title('3D Far-Field Pattern');
    axis equal;
    view(45, 30);
    colorbar;
    colormap('jet');
    light('Position', [1, 1, 1]);
    lighting gouraud;
    
    img_3d_path = fullfile(img_folder, 'pattern3d.png');
    saveas(fig_3d, img_3d_path);
    close(fig_3d);
    
    % 2D 패턴 컷 이미지 생성
    fig_2d = figure('Visible', 'off', 'Position', [0, 0, 800, 400]);
    
    subplot(1, 2, 1);
    [~, idx_E] = min(abs(phi_unique_ff));
    E_cut_E = E_2D_ff(:, idx_E);
    plot(theta_unique * 180 / pi, E_cut_E, 'b-', 'LineWidth', 2);
    xlabel('Theta (degrees)');
    ylabel('Normalized Pattern (dB)');
    title('E-plane (φ = 0°)');
    xlim([0, 180]);
    ylim([-40, 0]);
    grid on;
    
    subplot(1, 2, 2);
    [~, idx_H] = min(abs(phi_unique_ff - pi/2));
    E_cut_H = E_2D_ff(:, idx_H);
    plot(theta_unique * 180 / pi, E_cut_H, 'r-', 'LineWidth', 2);
    xlabel('Theta (degrees)');
    ylabel('Normalized Pattern (dB)');
    title('H-plane (φ = 90°)');
    xlim([0, 180]);
    ylim([-40, 0]);
    grid on;
    
    img_2d_path = fullfile(img_folder, 'pattern2d.png');
    saveas(fig_2d, img_2d_path);
    close(fig_2d);
    
    % 극좌표 패턴 이미지 생성
    fig_polar = figure('Visible', 'off', 'Position', [0, 0, 600, 500]);
    
    theta_full = [-flip(theta_unique(2:end)); theta_unique];
    E_cut_E_full = [flip(E_cut_E(2:end)); E_cut_E];
    E_cut_H_full = [flip(E_cut_H(2:end)); E_cut_H];
    
    E_E_plot = E_cut_E_full + 40;
    E_E_plot(E_E_plot < 0) = 0;
    E_H_plot = E_cut_H_full + 40;
    E_H_plot(E_H_plot < 0) = 0;
    
    polarplot(theta_full, E_E_plot, 'b-', 'LineWidth', 2, 'DisplayName', 'E-plane');
    hold on;
    polarplot(theta_full, E_H_plot, 'r-', 'LineWidth', 2, 'DisplayName', 'H-plane');
    hold off;
    
    ax = gca;
    ax.ThetaZeroLocation = 'top';
    ax.ThetaDir = 'clockwise';
    ax.RLim = [0, 40];
    legend('Location', 'best');
    title('Polar Pattern');
    
    img_polar_path = fullfile(img_folder, 'pattern_polar.png');
    saveas(fig_polar, img_polar_path);
    close(fig_polar);
    
    % HTML 파일 생성
    fid = fopen(filepath, 'w');
    
    % HTML 헤더
    fprintf(fid, '<!DOCTYPE html>\n');
    fprintf(fid, '<html lang="ko">\n');
    fprintf(fid, '<head>\n');
    fprintf(fid, '    <meta charset="UTF-8">\n');
    fprintf(fid, '    <meta name="viewport" content="width=device-width, initial-scale=1.0">\n');
    fprintf(fid, '    <title>Cylindrical NF2FF Analysis Report</title>\n');
    fprintf(fid, '    <style>\n');
    fprintf(fid, '        body { font-family: Arial, sans-serif; margin: 40px; background-color: #f5f5f5; }\n');
    fprintf(fid, '        .container { max-width: 1000px; margin: 0 auto; background-color: white; padding: 30px; box-shadow: 0 0 10px rgba(0,0,0,0.1); }\n');
    fprintf(fid, '        h1 { color: #2c3e50; border-bottom: 3px solid #3498db; padding-bottom: 10px; }\n');
    fprintf(fid, '        h2 { color: #34495e; border-left: 4px solid #3498db; padding-left: 10px; margin-top: 30px; }\n');
    fprintf(fid, '        table { border-collapse: collapse; width: 100%%; margin: 20px 0; }\n');
    fprintf(fid, '        th, td { border: 1px solid #ddd; padding: 12px; text-align: left; }\n');
    fprintf(fid, '        th { background-color: #3498db; color: white; }\n');
    fprintf(fid, '        tr:nth-child(even) { background-color: #f9f9f9; }\n');
    fprintf(fid, '        .image-container { text-align: center; margin: 20px 0; }\n');
    fprintf(fid, '        .image-container img { max-width: 100%%; height: auto; border: 1px solid #ddd; }\n');
    fprintf(fid, '        .caption { font-style: italic; color: #666; margin-top: 5px; }\n');
    fprintf(fid, '        .highlight { background-color: #e8f4f8; padding: 15px; border-radius: 5px; margin: 15px 0; }\n');
    fprintf(fid, '        .footer { text-align: center; margin-top: 40px; padding-top: 20px; border-top: 1px solid #ddd; color: #888; }\n');
    fprintf(fid, '    </style>\n');
    fprintf(fid, '</head>\n');
    fprintf(fid, '<body>\n');
    fprintf(fid, '<div class="container">\n');
    
    % 제목
    fprintf(fid, '    <h1>Cylindrical NF2FF Analysis Report</h1>\n');
    fprintf(fid, '    <p><strong>생성 일시:</strong> %s</p>\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'));
    
    % 측정 파라미터 섹션
    fprintf(fid, '    <h2>1. 측정 파라미터</h2>\n');
    fprintf(fid, '    <table>\n');
    fprintf(fid, '        <tr><th>파라미터</th><th>값</th><th>단위</th></tr>\n');
    fprintf(fid, '        <tr><td>주파수</td><td>%.6f</td><td>GHz</td></tr>\n', params.frequency / 1e9);
    fprintf(fid, '        <tr><td>파장</td><td>%.4f</td><td>mm</td></tr>\n', 3e8 / params.frequency * 1000);
    fprintf(fid, '        <tr><td>스캔 반경</td><td>%.4f</td><td>m</td></tr>\n', params.scan_radius);
    fprintf(fid, '        <tr><td>Z 범위 (최소)</td><td>%.4f</td><td>m</td></tr>\n', params.z_range(1));
    fprintf(fid, '        <tr><td>Z 범위 (최대)</td><td>%.4f</td><td>m</td></tr>\n', params.z_range(2));
    
    if isfield(params, 'zero_padding')
        fprintf(fid, '        <tr><td>제로 패딩</td><td>%dx</td><td>-</td></tr>\n', params.zero_padding);
    end
    if isfield(params, 'window_type')
        fprintf(fid, '        <tr><td>윈도우 함수</td><td>%s</td><td>-</td></tr>\n', params.window_type);
    end
    if isfield(params, 'probe_type')
        fprintf(fid, '        <tr><td>프로브 유형</td><td>%s</td><td>-</td></tr>\n', params.probe_type);
    end
    
    fprintf(fid, '    </table>\n');
    
    % 안테나 파라미터 결과 섹션
    fprintf(fid, '    <h2>2. 안테나 파라미터 결과</h2>\n');
    fprintf(fid, '    <div class="highlight">\n');
    fprintf(fid, '        <h3 style="margin-top: 0;">주요 결과 요약</h3>\n');
    fprintf(fid, '        <p><strong>지향성:</strong> %.2f dBi</p>\n', results.directivity);
    fprintf(fid, '    </div>\n');
    
    fprintf(fid, '    <table>\n');
    fprintf(fid, '        <tr><th>파라미터</th><th>E-plane</th><th>H-plane</th><th>단위</th></tr>\n');
    fprintf(fid, '        <tr><td>반전력 빔폭 (HPBW)</td><td>%.2f</td><td>%.2f</td><td>degrees</td></tr>\n', ...
            results.hpbw_E, results.hpbw_H);
    fprintf(fid, '        <tr><td>부엽 레벨 (SLL)</td><td>%.2f</td><td>%.2f</td><td>dB</td></tr>\n', ...
            results.sll_E, results.sll_H);
    fprintf(fid, '    </table>\n');
    
    % Near-Field 데이터 섹션
    fprintf(fid, '    <h2>3. Near-Field 측정 데이터</h2>\n');
    fprintf(fid, '    <div class="image-container">\n');
    fprintf(fid, '        <img src="%s_images/nearfield.png" alt="Near-Field Data">\n', name);
    fprintf(fid, '        <p class="caption">그림 1. 측정된 Near-Field 진폭 분포 (dB)</p>\n');
    fprintf(fid, '    </div>\n');
    
    % Near-Field 데이터 통계
    fprintf(fid, '    <table>\n');
    fprintf(fid, '        <tr><th>통계</th><th>값</th></tr>\n');
    fprintf(fid, '        <tr><td>총 측정 포인트</td><td>%d</td></tr>\n', length(data_nf.phi));
    fprintf(fid, '        <tr><td>Phi 포인트 수</td><td>%d</td></tr>\n', n_phi);
    fprintf(fid, '        <tr><td>Z 포인트 수</td><td>%d</td></tr>\n', n_z);
    fprintf(fid, '        <tr><td>Phi 범위</td><td>%.1f° ~ %.1f°</td></tr>\n', ...
            min(phi_unique) * 180/pi, max(phi_unique) * 180/pi);
    fprintf(fid, '        <tr><td>Z 범위</td><td>%.3f ~ %.3f m</td></tr>\n', min(z_unique), max(z_unique));
    fprintf(fid, '    </table>\n');
    
    % Far-Field 패턴 섹션
    fprintf(fid, '    <h2>4. Far-Field 방사 패턴</h2>\n');
    
    fprintf(fid, '    <h3>4.1 3D 패턴</h3>\n');
    fprintf(fid, '    <div class="image-container">\n');
    fprintf(fid, '        <img src="%s_images/pattern3d.png" alt="3D Pattern">\n', name);
    fprintf(fid, '        <p class="caption">그림 2. 3D Far-Field 방사 패턴</p>\n');
    fprintf(fid, '    </div>\n');
    
    fprintf(fid, '    <h3>4.2 2D 패턴 컷</h3>\n');
    fprintf(fid, '    <div class="image-container">\n');
    fprintf(fid, '        <img src="%s_images/pattern2d.png" alt="2D Pattern Cuts">\n', name);
    fprintf(fid, '        <p class="caption">그림 3. E-plane 및 H-plane 패턴 컷</p>\n');
    fprintf(fid, '    </div>\n');
    
    fprintf(fid, '    <h3>4.3 극좌표 패턴</h3>\n');
    fprintf(fid, '    <div class="image-container">\n');
    fprintf(fid, '        <img src="%s_images/pattern_polar.png" alt="Polar Pattern">\n', name);
    fprintf(fid, '        <p class="caption">그림 4. 극좌표 방사 패턴</p>\n');
    fprintf(fid, '    </div>\n');
    
    % 처리 정보 섹션
    fprintf(fid, '    <h2>5. 처리 정보</h2>\n');
    fprintf(fid, '    <table>\n');
    fprintf(fid, '        <tr><th>항목</th><th>정보</th></tr>\n');
    fprintf(fid, '        <tr><td>처리 소프트웨어</td><td>Cylindrical NF2FF Analysis Tool v1.0</td></tr>\n');
    fprintf(fid, '        <tr><td>처리 알고리즘</td><td>Cylindrical Mode Expansion + FFT</td></tr>\n');
    fprintf(fid, '        <tr><td>MATLAB 버전</td><td>%s</td></tr>\n', version);
    fprintf(fid, '    </table>\n');
    
    % 푸터
    fprintf(fid, '    <div class="footer">\n');
    fprintf(fid, '        <p>Generated by Cylindrical NF2FF Analysis Tool</p>\n');
    fprintf(fid, '        <p>%s</p>\n', datestr(now, 'yyyy-mm-dd'));
    fprintf(fid, '    </div>\n');
    
    fprintf(fid, '</div>\n');
    fprintf(fid, '</body>\n');
    fprintf(fid, '</html>\n');
    
    fclose(fid);
    
    fprintf('HTML 리포트 생성 완료: %s\n', filepath);
end

%% 데이터 저장 함수들
function saveFFDataToMAT(filepath, data_ff, params)
    % Far-Field 데이터를 MAT 파일로 저장
    
    save(filepath, 'data_ff', 'params');
    fprintf('MAT 파일 저장 완료: %s\n', filepath);
end

function saveFFDataToCSV(filepath, data_ff)
    % Far-Field 데이터를 CSV 파일로 저장
    
    % 데이터 준비
    theta_deg = data_ff.theta * 180 / pi;
    phi_deg = data_ff.phi * 180 / pi;
    E_theta_mag = abs(data_ff.E_theta);
    E_theta_phase = angle(data_ff.E_theta) * 180 / pi;
    E_phi_mag = abs(data_ff.E_phi);
    E_phi_phase = angle(data_ff.E_phi) * 180 / pi;
    E_total = sqrt(E_theta_mag.^2 + E_phi_mag.^2);
    E_total_dB = 20 * log10(E_total / max(E_total) + eps);
    
    % 테이블 생성
    T = table(theta_deg, phi_deg, E_theta_mag, E_theta_phase, ...
              E_phi_mag, E_phi_phase, E_total, E_total_dB, ...
              'VariableNames', {'Theta_deg', 'Phi_deg', 'E_theta_mag', 'E_theta_phase', ...
                                'E_phi_mag', 'E_phi_phase', 'E_total', 'E_total_dB'});
    
    % CSV 저장
    writetable(T, filepath);
    fprintf('CSV 파일 저장 완료: %s\n', filepath);
end

%% 데이터 검증 함수들
function validateNFData(data_nf, params)
    % Near-Field 데이터 유효성 검증
    %
    % 입력:
    %   data_nf - Near-Field 데이터 구조체
    %   params  - 파라미터 구조체
    
    fprintf('Near-Field 데이터 검증 중...\n');
    
    c = 3e8;
    lambda = c / params.frequency;
    
    % 1. 필수 필드 확인
    required_fields = {'phi', 'z', 'E'};
    for i = 1:length(required_fields)
        if ~isfield(data_nf, required_fields{i})
            error('필수 필드 누락: %s', required_fields{i});
        end
    end
    
    % 2. 데이터 크기 일관성 확인
    n_phi = length(data_nf.phi);
    n_z_check = length(data_nf.z);
    n_E = size(data_nf.E, 1);
    
    if n_phi ~= n_E || n_z_check ~= n_E
        error('데이터 크기 불일치: phi(%d), z(%d), E(%d)', n_phi, n_z_check, n_E);
    end
    
    % 3. 샘플링 간격 확인
    phi_unique = unique(data_nf.phi);
    z_unique = unique(data_nf.z);
    
    delta_phi = mean(diff(sort(phi_unique)));
    delta_z = mean(diff(sort(z_unique)));
    
    % Nyquist 기준 확인 (lambda/2 이하)
    arc_length = params.scan_radius * delta_phi;
    
    if arc_length > lambda / 2
        warning('Phi 방향 샘플링 간격(%.3f mm)이 Nyquist 기준(%.3f mm)을 초과합니다.', ...
                arc_length * 1000, lambda / 2 * 1000);
    end
    
    if delta_z > lambda / 2
        warning('Z 방향 샘플링 간격(%.3f mm)이 Nyquist 기준(%.3f mm)을 초과합니다.', ...
                delta_z * 1000, lambda / 2 * 1000);
    end
    
    % 4. 데이터 범위 확인
    if any(isnan(data_nf.E(:))) || any(isinf(data_nf.E(:)))
        warning('데이터에 NaN 또는 Inf 값이 포함되어 있습니다.');
    end
    
    % 5. 동적 범위 확인
    if size(data_nf.E, 2) >= 1
        E_amp = data_nf.E(:, 1);
        if all(E_amp == E_amp(1))
            E_amp = abs(data_nf.E(:, 1));
        end
    else
        E_amp = abs(data_nf.E(:, 1));
    end
    
    dynamic_range = 20 * log10(max(E_amp) / (min(E_amp(E_amp > 0)) + eps));
    
    if dynamic_range < 20
        warning('동적 범위(%.1f dB)가 낮습니다. 측정 품질을 확인하세요.', dynamic_range);
    end
    
    fprintf('데이터 검증 완료:\n');
    fprintf('  총 포인트: %d\n', n_E);
    fprintf('  Phi 포인트: %d (간격: %.2f°)\n', length(phi_unique), delta_phi * 180 / pi);
    fprintf('  Z 포인트: %d (간격: %.2f mm)\n', length(z_unique), delta_z * 1000);
    fprintf('  동적 범위: %.1f dB\n', dynamic_range);
end

function [is_valid, quality_metrics] = assessDataQuality(data_nf, params)
    % 데이터 품질 평가
    %
    % 입력:
    %   data_nf - Near-Field 데이터 구조체
    %   params  - 파라미터 구조체
    %
    % 출력:
    %   is_valid        - 유효성 여부
    %   quality_metrics - 품질 지표 구조체
    
    fprintf('데이터 품질 평가 중...\n');
    
    c = 3e8;
    lambda = c / params.frequency;
    
    quality_metrics = struct();
    is_valid = true;
    
    % 복소 전계 추출
    if size(data_nf.E, 2) >= 2
        E_complex = data_nf.E(:, 1) .* exp(1j * data_nf.E(:, 2));
    else
        E_complex = data_nf.E(:, 1);
    end
    
    E_amp = abs(E_complex);
    E_phase = angle(E_complex);
    
    % 1. 동적 범위
    quality_metrics.dynamic_range = 20 * log10(max(E_amp) / (min(E_amp(E_amp > 0)) + eps));
    
    % 2. 신호 대 잡음비 추정 (가장자리 영역 기준)
    phi_unique = unique(data_nf.phi);
    z_unique = unique(data_nf.z);
    n_phi = length(phi_unique);
    n_z = length(z_unique);
    
    E_2D = reshape(E_amp, n_z, n_phi);
    
    % 중심 영역과 가장자리 영역 비교
    center_region = E_2D(round(n_z*0.3):round(n_z*0.7), round(n_phi*0.3):round(n_phi*0.7));
    edge_region = [E_2D(1:round(n_z*0.1), :); E_2D(round(n_z*0.9):end, :)];
    
    signal_power = mean(center_region(:).^2);
    noise_power = mean(edge_region(:).^2);
    
    quality_metrics.snr_estimate = 10 * log10(signal_power / (noise_power + eps));
    
    % 3. 위상 연속성
    E_2D_complex = reshape(E_complex, n_z, n_phi);
    phase_2D = angle(E_2D_complex);
    
    % 위상 기울기 계산
    [grad_phi, grad_z] = gradient(phase_2D);
    phase_discontinuity = sum(abs(grad_phi(:)) > pi/2) + sum(abs(grad_z(:)) > pi/2);
    quality_metrics.phase_discontinuities = phase_discontinuity;
    quality_metrics.phase_discontinuity_ratio = phase_discontinuity / numel(phase_2D);
    
    % 4. 샘플링 적합성
    delta_phi = mean(diff(sort(phi_unique)));
    delta_z = mean(diff(sort(z_unique)));
    
    arc_length = params.scan_radius * delta_phi;
    quality_metrics.sampling_phi = arc_length / (lambda / 2);  % Nyquist 기준 대비
    quality_metrics.sampling_z = delta_z / (lambda / 2);
    
    % 5. 트렁케이션 레벨
    % 가장자리에서의 신호 레벨
    edge_level_z = mean([mean(E_2D(1, :)), mean(E_2D(end, :))]);
    edge_level_phi = mean([mean(E_2D(:, 1)), mean(E_2D(:, end))]);
    max_level = max(E_2D(:));
    
    quality_metrics.truncation_level_z = 20 * log10(edge_level_z / max_level + eps);
    quality_metrics.truncation_level_phi = 20 * log10(edge_level_phi / max_level + eps);
    
    % 품질 판정
    quality_score = 0;
    
    if quality_metrics.dynamic_range >= 30
        quality_score = quality_score + 25;
    elseif quality_metrics.dynamic_range >= 20
        quality_score = quality_score + 15;
    end
    
    if quality_metrics.snr_estimate >= 30
        quality_score = quality_score + 25;
    elseif quality_metrics.snr_estimate >= 20
        quality_score = quality_score + 15;
    end
    
    if quality_metrics.sampling_phi <= 1 && quality_metrics.sampling_z <= 1
        quality_score = quality_score + 25;
    elseif quality_metrics.sampling_phi <= 1.5 && quality_metrics.sampling_z <= 1.5
        quality_score = quality_score + 15;
    end
    
    if quality_metrics.truncation_level_z <= -30 && quality_metrics.truncation_level_phi <= -30
        quality_score = quality_score + 25;
    elseif quality_metrics.truncation_level_z <= -20 && quality_metrics.truncation_level_phi <= -20
        quality_score = quality_score + 15;
    end
    
    quality_metrics.overall_score = quality_score;
    
    if quality_score >= 70
        quality_metrics.quality_grade = 'Excellent';
    elseif quality_score >= 50
        quality_metrics.quality_grade = 'Good';
    elseif quality_score >= 30
        quality_metrics.quality_grade = 'Fair';
        is_valid = true;
        warning('데이터 품질이 보통입니다. 결과 해석에 주의가 필요합니다.');
    else
        quality_metrics.quality_grade = 'Poor';
        is_valid = false;
        warning('데이터 품질이 낮습니다. 측정을 다시 수행하는 것을 권장합니다.');
    end
    
    % 결과 출력
    fprintf('\n=== 데이터 품질 평가 결과 ===\n');
    fprintf('동적 범위: %.1f dB\n', quality_metrics.dynamic_range);
    fprintf('추정 SNR: %.1f dB\n', quality_metrics.snr_estimate);
    fprintf('샘플링 (Nyquist 대비): Phi=%.2f, Z=%.2f\n', ...
            quality_metrics.sampling_phi, quality_metrics.sampling_z);
    fprintf('트렁케이션 레벨: Z=%.1f dB, Phi=%.1f dB\n', ...
            quality_metrics.truncation_level_z, quality_metrics.truncation_level_phi);
    fprintf('위상 불연속 비율: %.2f%%\n', quality_metrics.phase_discontinuity_ratio * 100);
    fprintf('종합 점수: %d/100\n', quality_score);
    fprintf('품질 등급: %s\n', quality_metrics.quality_grade);
    fprintf('=============================\n\n');
end

%% 메인 실행 함수
function main()
    % 메인 실행 함수
    %
    % 사용 예시:
    %   main()  - GUI 모드로 실행
    %   또는 스크립트 모드로 개별 함수 호출
    
    fprintf('\n');
    printHeader('Cylindrical NF2FF Analysis Tool v1.0');
    fprintf('\n');
    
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
            launchNF2FFGui();
            
        case '2'
            fprintf('스크립트 모드로 예제를 실행합니다...\n');
            runExampleScript();
            
        case '3'
            fprintf('프로그램을 종료합니다.\n');
            return;
            
        otherwise
            fprintf('잘못된 선택입니다. GUI 모드로 시작합니다...\n');
            launchNF2FFGui();
    end
end

function runExampleScript()
    % 예제 스크립트 실행
    
    printSubHeader('예제 데이터 생성');
    
    % 파라미터 설정
    params = getDefaultParams();
    params.frequency = 10e9;        % 10 GHz
    params.scan_radius = 0.5;       % 0.5 m
    params.z_range = [-0.3, 0.3];   % Z 범위
    params.n_phi = 180;             % Phi 포인트 수
    params.n_z = 121;               % Z 포인트 수
    
    % 시뮬레이션 Near-Field 데이터 생성
    fprintf('시뮬레이션 데이터 생성 중...\n');
    data_nf = generateSimulatedNFData(params);
    
    % 데이터 품질 평가
    printSubHeader('데이터 품질 평가');
    [is_valid, quality_metrics] = assessDataQuality(data_nf, params);
    
    if ~is_valid
        fprintf('데이터 품질이 낮아 처리를 중단합니다.\n');
        return;
    end
    
    % NF2FF 변환
    printSubHeader('NF2FF 변환 수행');
    data_ff = cylindricalNF2FF(data_nf, params);
    
    % 안테나 파라미터 계산
    printSubHeader('안테나 파라미터 계산');
    directivity = calculateDirectivity(data_ff);
    [hpbw_E, bw_E] = calculateBeamwidth(data_ff, 0);
    [hpbw_H, bw_H] = calculateBeamwidth(data_ff, pi/2);
    [sll_E, sll_angles_E] = calculateSidelobeLevel(data_ff, 0);
    [sll_H, sll_angles_H] = calculateSidelobeLevel(data_ff, pi/2);
    
    fprintf('\n=== 안테나 파라미터 결과 ===\n');
    fprintf('지향성: %.2f dBi\n', directivity);
    fprintf('\nE-plane (φ = 0°):\n');
    fprintf('  HPBW: %.2f°\n', hpbw_E * 180 / pi);
    fprintf('  SLL: %.2f dB\n', sll_E);
    fprintf('\nH-plane (φ = 90°):\n');
    fprintf('  HPBW: %.2f°\n', hpbw_H * 180 / pi);
    fprintf('  SLL: %.2f dB\n', sll_H);
    fprintf('=============================\n');
    
    % 결과 시각화
    printSubHeader('결과 시각화');
    
    % Near-Field 데이터 플롯
    figure('Name', 'Near-Field Data', 'Position', [50, 50, 800, 600]);
    phi_unique = unique(data_nf.phi);
    z_unique = unique(data_nf.z);
    n_phi = length(phi_unique);
    n_z = length(z_unique);
    
    E_amp = data_nf.E(:, 1);
    E_amp_dB = 20 * log10(E_amp / max(E_amp) + eps);
    E_2D = reshape(E_amp_dB, n_z, n_phi);
    
    subplot(2, 2, 1);
    imagesc(phi_unique * 180 / pi, z_unique * 1000, E_2D);
    xlabel('Phi (degrees)');
    ylabel('Z (mm)');
    title('Near-Field Amplitude (dB)');
    colorbar;
    colormap('jet');
    caxis([-40, 0]);
    axis xy;
    
    E_phase = data_nf.E(:, 2) * 180 / pi;
    E_phase_2D = reshape(E_phase, n_z, n_phi);
    
    subplot(2, 2, 2);
    imagesc(phi_unique * 180 / pi, z_unique * 1000, E_phase_2D);
    xlabel('Phi (degrees)');
    ylabel('Z (mm)');
    title('Near-Field Phase (degrees)');
    colorbar;
    colormap('hsv');
    axis xy;
    
    % Far-Field 3D 패턴
    subplot(2, 2, [3, 4]);
    theta_unique = unique(data_ff.theta);
    phi_unique_ff = unique(data_ff.phi);
    n_theta = length(theta_unique);
    n_phi_ff = length(phi_unique_ff);
    
    E_total = sqrt(abs(data_ff.E_theta).^2 + abs(data_ff.E_phi).^2);
    E_total_dB = 20 * log10(E_total / max(E_total) + eps);
    E_2D_ff = reshape(E_total_dB, n_theta, n_phi_ff);
    
    [PHI, THETA] = meshgrid(phi_unique_ff, theta_unique);
    R = E_2D_ff + 40;
    R(R < 0) = 0;
    R = R / 40;
    
    X = R .* sin(THETA) .* cos(PHI);
    Y = R .* sin(THETA) .* sin(PHI);
    Z = R .* cos(THETA);
    
    surf(X, Y, Z, E_2D_ff, 'EdgeColor', 'none');
    title('3D Far-Field Pattern');
    axis equal;
    view(45, 30);
    colorbar;
    colormap('jet');
    xlabel('X');
    ylabel('Y');
    zlabel('Z');
    
    % 2D 패턴 컷
    figure('Name', 'Pattern Cuts', 'Position', [100, 100, 1000, 400]);
    
    subplot(1, 3, 1);
    [~, idx_E] = min(abs(phi_unique_ff));
    E_cut_E = E_2D_ff(:, idx_E);
    plot(theta_unique * 180 / pi, E_cut_E, 'b-', 'LineWidth', 2);
    xlabel('Theta (degrees)');
    ylabel('Normalized Pattern (dB)');
    title('E-plane (φ = 0°)');
    xlim([0, 180]);
    ylim([-40, 0]);
    grid on;
    
    subplot(1, 3, 2);
    [~, idx_H] = min(abs(phi_unique_ff - pi/2));
    E_cut_H = E_2D_ff(:, idx_H);
    plot(theta_unique * 180 / pi, E_cut_H, 'r-', 'LineWidth', 2);
    xlabel('Theta (degrees)');
    ylabel('Normalized Pattern (dB)');
    title('H-plane (φ = 90°)');
    xlim([0, 180]);
    ylim([-40, 0]);
    grid on;
    
    subplot(1, 3, 3);
    theta_full = [-flip(theta_unique(2:end)); theta_unique];
    E_cut_E_full = [flip(E_cut_E(2:end)); E_cut_E];
    E_cut_H_full = [flip(E_cut_H(2:end)); E_cut_H];
    
    E_E_plot = E_cut_E_full + 40;
    E_E_plot(E_E_plot < 0) = 0;
    E_H_plot = E_cut_H_full + 40;
    E_H_plot(E_H_plot < 0) = 0;
    
    polarplot(theta_full, E_E_plot, 'b-', 'LineWidth', 2, 'DisplayName', 'E-plane');
    hold on;
    polarplot(theta_full, E_H_plot, 'r-', 'LineWidth', 2, 'DisplayName', 'H-plane');
    hold off;
    
    ax = gca;
    ax.ThetaZeroLocation = 'top';
    ax.ThetaDir = 'clockwise';
    ax.RLim = [0, 40];
    legend('Location', 'best');
    title('Polar Pattern');
    
    fprintf('\n예제 실행 완료!\n');
end

function data_nf = generateSimulatedNFData(params)
    % 시뮬레이션 Near-Field 데이터 생성
    %
    % 입력:
    %   params - 파라미터 구조체
    %
    % 출력:
    %   data_nf - 시뮬레이션 Near-Field 데이터 구조체
    
    c = 3e8;
    lambda = c / params.frequency;
    k = 2 * pi / lambda;
    
    % 그리드 생성
    phi_vec = linspace(0, 2*pi - 2*pi/params.n_phi, params.n_phi);
    z_vec = linspace(params.z_range(1), params.z_range(2), params.n_z);
    
    [PHI, Z] = meshgrid(phi_vec, z_vec);
    phi = PHI(:);
    z = Z(:);
    
    rho = params.scan_radius;
    
    % 가상 안테나 파라미터 (혼 안테나 가정)
    a = 3 * lambda;  % 애퍼처 너비
    b = 2 * lambda;  % 애퍼처 높이
    
    % 측정점의 직교 좌표
    x_meas = rho * cos(phi);
    y_meas = rho * sin(phi);
    z_meas = z;
    
    % 원점에서의 거리
    r = sqrt(x_meas.^2 + y_meas.^2 + z_meas.^2);
    
    % 방향 각도
    theta = acos(z_meas ./ (r + eps));
    phi_dir = atan2(y_meas, x_meas);
    
    % 혼 안테나 패턴 (단순화)
    u = k * a / 2 * sin(theta) .* cos(phi_dir - phi);
    v = k * b / 2 * sin(theta) .* sin(phi_dir - phi);
    
    pattern_E = sinc(u / pi);
    pattern_H = cos(v) ./ (1 - (2 * v / pi).^2 + eps);
    pattern_H(abs(abs(v) - pi/2) < 0.05) = 0.5;
    
    antenna_pattern = abs(pattern_E .* pattern_H) .* cos(theta);
    
    % 전계 계산 (구면파 전파)
    E_complex = antenna_pattern ./ r .* exp(-1j * k * r);
    
    % 잡음 추가 (40 dB SNR)
    noise_level = max(abs(E_complex)) * 10^(-40/20);
    noise = noise_level * (randn(size(E_complex)) + 1j * randn(size(E_complex))) / sqrt(2);
    E_complex = E_complex + noise;
    
    % 데이터 구조체 생성
    data_nf = struct();
    data_nf.phi = phi;
    data_nf.z = z;
    data_nf.E = [abs(E_complex), angle(E_complex)];
    
    fprintf('시뮬레이션 데이터 생성 완료: %d 포인트\n', length(phi));
end

%% 프로그램 시작점
% main();  % 주석 해제하여 실행

fprintf('Cylindrical NF2FF Analysis Tool이 로드되었습니다.\n');
fprintf('main() 함수를 호출하여 시작하거나, 개별 함수를 직접 사용할 수 있습니다.\n');
fprintf('\n');
fprintf('주요 함수:\n');
fprintf('  - cylindricalNF2FF(data_nf, params): NF2FF 변환\n');
fprintf('  - calculateDirectivity(data_ff): 지향성 계산\n');
fprintf('  - calculateBeamwidth(data_ff, phi_cut): 빔폭 계산\n');
fprintf('  - calculateSidelobeLevel(data_ff, phi_cut): 부엽 레벨 계산\n');
fprintf('  - launchNF2FFGui(): GUI 실행\n');
fprintf('  - main(): 메인 메뉴 실행\n');
```

---

이것으로 **Cylindrical Near-Field to Far-Field 변환 MATLAB 코드**가 완성되었습니다.

## 코드 요약

### 주요 기능

1. **NF2FF 변환**: `cylindricalNF2FF()` - 원통형 스캔 데이터를 Far-Field 패턴으로 변환
2. **안테나 파라미터 계산**:
   - `calculateDirectivity()`: 지향성 계산
   - `calculateBeamwidth()`: HPBW 및 빔폭 계산
   - `calculateSidelobeLevel()`: 부엽 레벨 계산

3. **보정 기능**:
   - `applyProbeCorrection()`: 프로브 패턴 보정
   - `correctPositionErrors()`: 위치 오차 보정
   - `correctCableReflection()`: 케이블 반사 보정
   - `correctDrift()`: 시스템 드리프트 보정

4. **데이터 I/O**:
   - `loadNFData()`: 다양한 형식의 데이터 로드
   - `saveFFDataToMAT()`, `saveFFDataToCSV()`: 결과 저장

5. **시각화 및 리포트**:
   - `launchNF2FFGui()`: GUI 기반 분석 도구
   - `generateReport()`: PDF/HTML 리포트 생성

6. **품질 평가**:
   - `validateNFData()`: 데이터 유효성 검증
   - `assessDataQuality()`: 품질 지표 평가

### 사용 방법

```matlab
% 1. GUI 모드
main()  % 또는 launchNF2FFGui()

% 2. 스크립트 모드
params = getDefaultParams();
params.frequency = 10e9;
params.scan_radius = 0.5;

data_nf = loadNFData('measurement.mat');
data_ff = cylindricalNF2FF(data_nf, params);
directivity = calculateDirectivity(data_ff);
```