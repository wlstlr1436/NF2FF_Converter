## ========================================================================
##  plot_results.m
##  결과 시각화 (2 x 3 Figure) 및 PNG 저장
##
##  plot_results (E_nf, E_nf_y, E_co, x_m, y_m, kx, ky, theta, ...
##                e_plane, h_plane, e_plane_cx, h_plane_cx, frequency, max_theta, dynamic_range)
##
##  입력:
##    E_nf, E_nf_y   - 근접장 복소 전계 (E//X 프로브, E//Y 프로브)
##    E_co           - Ludwig-3 공편파 원거리장 (vector_far_field 출력)
##    x_m, y_m       - X, Y 좌표 벡터 [m]
##    kx, ky         - 공간 주파수 행벡터 [rad/m]
##    theta          - 천정각 행렬 [deg] (비가시 영역 = NaN)
##    e_plane, h_plane       - 공편파 컷 구조체 (get_pattern_cuts 출력)
##    e_plane_cx, h_plane_cx - 교차편파 컷 구조체 (공편파 피크 기준)
##    frequency      - 주파수 [Hz]
##    max_theta      - 최대 표시 각도 [deg]
##    dynamic_range  - 동적 범위 [dB]
##
##  배치:  [1] 근접장 진폭 E//X   [2] 근접장 진폭 E//Y   [3] 원거리장 공편파 2D 맵
##         [4] 근접장 위상 E//X   [5] 근접장 위상 E//Y   [6] 공편파/교차편파 컷
##
##  참고: - Octave 의 colormap 은 axes 가 아니라 figure 단위이므로 모든 패널에 jet 을 쓴다.
##        - 색상 축 범위는 clim 으로 지정한다 (Octave 10 에서 추가된 함수, 기존 caxis 는 legacy).
## ========================================================================
function plot_results (E_nf, E_nf_y, E_co, x_m, y_m, kx, ky, theta, ...
                       e_plane, h_plane, e_plane_cx, h_plane_cx, frequency, max_theta, dynamic_range)

  c = 299792458;
  k = 2 * pi * frequency / c;

  x_cm = x_m * 100;
  y_cm = y_m * 100;

  figure ("Position", [100, 100, 1500, 900]);
  colormap (jet);

  ## 근접장 진폭 [dB]: 두 편파의 상대 레벨이 보이도록 큰 쪽 최대값을 공통 기준으로 사용
  nf_amp   = 20 * log10 (abs (E_nf)   + 1e-10);
  nf_amp_y = 20 * log10 (abs (E_nf_y) + 1e-10);
  nf_ref   = max ([nf_amp(:); nf_amp_y(:)]);

  ## ----------------------------------------------------------------------
  ## [1] 근접장 진폭, 프로브 E//X
  ## ----------------------------------------------------------------------
  subplot (2, 3, 1);
  imagesc (x_cm, y_cm, nf_amp - nf_ref);
  set (gca, "YDir", "normal");
  clim ([-dynamic_range, 0]);
  colorbar;
  xlabel ("X [cm]");
  ylabel ("Y [cm]");
  title ("NF Amplitude [dB], probe E//X");
  axis equal tight;

  ## ----------------------------------------------------------------------
  ## [2] 근접장 진폭, 프로브 E//Y
  ## ----------------------------------------------------------------------
  subplot (2, 3, 2);
  imagesc (x_cm, y_cm, nf_amp_y - nf_ref);
  set (gca, "YDir", "normal");
  clim ([-dynamic_range, 0]);
  colorbar;
  xlabel ("X [cm]");
  ylabel ("Y [cm]");
  title ("NF Amplitude [dB], probe E//Y");
  axis equal tight;

  ## ----------------------------------------------------------------------
  ## [3] 원거리장 공편파 2D 맵 (kx/k, ky/k 좌표)
  ## ----------------------------------------------------------------------
  co_db = 20 * log10 (abs (E_co) + 1e-30);
  co_db(! (theta <= max_theta)) = NaN;          # 표시각 밖과 비가시 영역은 제외
  co_db = co_db - max (co_db(:));               # 표시각 이내 최대값 기준 정규화
  co_db(isnan (co_db)) = -dynamic_range;        # 제외 영역은 가장 낮은 색으로 표시

  subplot (2, 3, 3);
  imagesc (kx / k, ky / k, co_db);
  set (gca, "YDir", "normal");
  clim ([-dynamic_range, 0]);
  colorbar;
  xlabel ("kx/k (sin(theta) cos(phi))");
  ylabel ("ky/k (sin(theta) sin(phi))");
  title ("Far-Field Co-pol (Ludwig-3) [dB]");
  xlim ([-1, 1]);
  ylim ([-1, 1]);
  axis equal;

  ## 가시영역 경계(단위원) 표시
  hold on;
  t = linspace (0, 2 * pi, 200);
  plot (cos (t), sin (t), "w--", "LineWidth", 2);
  hold off;

  ## ----------------------------------------------------------------------
  ## [4] 근접장 위상, 프로브 E//X
  ## ----------------------------------------------------------------------
  subplot (2, 3, 4);
  imagesc (x_cm, y_cm, rad2deg (angle (E_nf)));
  set (gca, "YDir", "normal");
  clim ([-180, 180]);
  colorbar;
  xlabel ("X [cm]");
  ylabel ("Y [cm]");
  title ("NF Phase [deg], probe E//X");
  axis equal tight;

  ## ----------------------------------------------------------------------
  ## [5] 근접장 위상, 프로브 E//Y
  ## ----------------------------------------------------------------------
  subplot (2, 3, 5);
  imagesc (x_cm, y_cm, rad2deg (angle (E_nf_y)));
  set (gca, "YDir", "normal");
  clim ([-180, 180]);
  colorbar;
  xlabel ("X [cm]");
  ylabel ("Y [cm]");
  title ("NF Phase [deg], probe E//Y");
  axis equal tight;

  ## ----------------------------------------------------------------------
  ## [6] 패턴 컷: 공편파(실선/파선), 교차편파(점선)
  ## ----------------------------------------------------------------------
  subplot (2, 3, 6);
  plot (e_plane.theta,    e_plane.pattern_db,    "b-",  "LineWidth", 2);
  hold on;
  plot (h_plane.theta,    h_plane.pattern_db,    "r--", "LineWidth", 2);
  plot (e_plane_cx.theta, e_plane_cx.pattern_db, "b:",  "LineWidth", 1.5);
  plot (h_plane_cx.theta, h_plane_cx.pattern_db, "r:",  "LineWidth", 1.5);
  hold off;
  xlabel ("Theta [deg]");
  ylabel ("Normalized Pattern [dB]");
  title ("Far-Field Pattern Cuts");
  xlim ([-max_theta, max_theta]);
  ylim ([-dynamic_range, 3]);
  grid on;
  legend ("Co phi=0 (XZ)", "Co phi=90 (YZ)", "Cross phi=0", "Cross phi=90", "Location", "south");

  ## 저장
  print ("nf2ff_results.png", "-dpng", "-r150");

endfunction
