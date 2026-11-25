## ========================================================================
##  plot_nearfield.m
##  근접장 결과 시각화 (Figure 1개) 및 PNG 저장
##
##  plot_nearfield (E_nf, E_nf_y, x_m, y_m, name, dynamic_range, png_file)
##
##  입력:
##    E_nf, E_nf_y  - 근접장 복소 전계 (E//X 프로브, E//Y 프로브).  측정하지 않은 편파는 []
##    x_m, y_m      - X, Y 좌표 벡터 [m]
##    name          - 측정 묶음 이름 (Figure 창 제목)
##    dynamic_range - 동적 범위 [dB]
##    png_file      - 저장할 PNG 파일 이름 ("" 이면 저장하지 않음)
##
##  배치: 측정한 편파마다 한 열.  윗줄 = 근접장 진폭 [dB], 아랫줄 = 근접장 위상 [deg]
##
##  참고: - Octave 의 colormap 은 axes 가 아니라 figure 단위이므로 모든 패널에 jet 을 쓴다.
##        - 색상 축 범위는 clim 으로 지정한다 (Octave 10 에서 추가된 함수, 기존 caxis 는 legacy).
## ========================================================================
function plot_nearfield (E_nf, E_nf_y, x_m, y_m, name, dynamic_range, png_file)

  x_cm = x_m * 100;
  y_cm = y_m * 100;

  ## 측정한 편파만 골라 한 열씩 그린다
  fields = {};
  labels = {};
  if (! isempty (E_nf))
    fields{end+1} = E_nf;
    labels{end+1} = "E//X";
  endif
  if (! isempty (E_nf_y))
    fields{end+1} = E_nf_y;
    labels{end+1} = "E//Y";
  endif
  n_col = numel (fields);

  ## 근접장 진폭 [dB]: 두 편파의 상대 레벨이 보이도록 큰 쪽 최대값을 공통 기준으로 사용
  nf_ref = -Inf;
  for ic = 1:n_col
    nf_ref = max (nf_ref, max (20 * log10 (abs (fields{ic}(:)) + 1e-10)));
  endfor

  figure ("Position", [100, 100, 700 * n_col, 900], "Name", sprintf ("%s  NF", name));
  colormap (jet);

  for ic = 1:n_col
    ## ----------------------------------------------------------------------
    ## 근접장 진폭
    ## ----------------------------------------------------------------------
    subplot (2, n_col, ic);
    imagesc (x_cm, y_cm, 20 * log10 (abs (fields{ic}) + 1e-10) - nf_ref);
    set (gca, "YDir", "normal");
    clim ([-dynamic_range, 0]);
    colorbar;
    xlabel ("X [cm]");
    ylabel ("Y [cm]");
    title (sprintf ("NF Amplitude [dB], probe %s", labels{ic}));
    axis equal tight;

    ## ----------------------------------------------------------------------
    ## 근접장 위상
    ## ----------------------------------------------------------------------
    subplot (2, n_col, n_col + ic);
    imagesc (x_cm, y_cm, rad2deg (angle (fields{ic})));
    set (gca, "YDir", "normal");
    clim ([-180, 180]);
    colorbar;
    xlabel ("X [cm]");
    ylabel ("Y [cm]");
    title (sprintf ("NF Phase [deg], probe %s", labels{ic}));
    axis equal tight;
  endfor

  ## 저장
  if (! isempty (png_file))
    print (png_file, "-dpng", "-r150");
  endif

endfunction
