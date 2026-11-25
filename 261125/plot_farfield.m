## ========================================================================
##  plot_farfield.m
##  원거리장 결과 시각화 (Figure 1개) 및 PNG 저장
##
##  plot_farfield (rec, max_theta, dynamic_range, png_file)
##
##  입력:
##    rec           - 원거리장 결과 레코드 (ff_store.m 의 필드 설명 참고)
##    max_theta     - 최대 표시 각도 [deg]
##    dynamic_range - 동적 범위 [dB]
##    png_file      - 저장할 PNG 파일 이름 ("" 이면 저장하지 않음)
##
##  배치:  [1] comp1 2D 맵   [2] comp2 2D 맵   [3] 주평면 컷 (comp1, comp2 각각 phi=0, phi=90)
##  2D 맵의 축은 선택한 좌표계와 단위 (rec.disp1, rec.disp2).  컷의 가로축은 부호 있는 theta 를
##  선택한 단위로 나타낸 것 (deg, rad, /k0 이면 sin(theta)).  측정하지 않은 성분은 "not measured".
##
##  참고: - Octave 의 colormap 은 axes 가 아니라 figure 단위이므로 jet 하나만 쓴다.
##        - 색상 축 범위는 clim 으로 지정한다 (Octave 10 에서 추가된 함수, 기존 caxis 는 legacy).
##        - 격자 축이 균일하지 않을 수 있어(/k0) 2D 맵은 imagesc 대신 pcolor 를 쓴다.
## ========================================================================
function plot_farfield (rec, max_theta, dynamic_range, png_file)

  comps   = {rec.E_comp1, rec.E_comp2};
  in_view = rec.theta <= max_theta;               # 표시각 이내 (가시영역 밖은 NaN -> false)
  col_in  = any (in_view, 1);                     # 표시각 이내 점이 있는 열 / 행
  row_in  = any (in_view, 2);

  figure ("Position", [100, 100, 1200, 900], ...
          "Name", sprintf ("%s  FF  %.4f GHz", rec.name, rec.frequency_ghz));
  colormap (jet);

  ## ----------------------------------------------------------------------
  ## [1], [2] 선택한 성분의 2D 맵 (표시각 밖은 가장 낮은 색으로 표시)
  ## ----------------------------------------------------------------------
  for ic = 1:2
    subplot (2, 2, ic);
    if (all (isnan (comps{ic}(:))))
      text (0.5, 0.5, sprintf ("%s: not measured", rec.comp_names{ic}), "HorizontalAlignment", "center");
      axis off;
      continue;
    endif
    pattern_db = 20 * log10 (abs (comps{ic}) / rec.ref_max + 1e-30);
    pattern_db(! in_view) = -dynamic_range;
    pcolor (rec.disp1, rec.disp2, pattern_db);
    shading flat;
    clim ([-dynamic_range, 0]);
    colorbar;
    xlabel (rec.label1);
    ylabel (rec.label2);
    title (sprintf ("Far-Field %s [dB], %s", rec.comp_names{ic}, rec.coord_system));
    axis equal;
    xlim ([min(rec.disp1(col_in)), max(rec.disp1(col_in))]);
    ylim ([min(rec.disp2(row_in)), max(rec.disp2(row_in))]);
  endfor

  ## ----------------------------------------------------------------------
  ## [3] 주평면 컷: comp1 (실선/파선), comp2 (점선)
  ## ----------------------------------------------------------------------
  subplot (2, 2, [3, 4]);
  cut_list = {rec.e_plane,    "b-",  1, "phi=0 (XZ)";
              rec.h_plane,    "r--", 1, "phi=90 (YZ)";
              rec.e_plane_cx, "b:",  2, "phi=0 (XZ)";
              rec.h_plane_cx, "r:",  2, "phi=90 (YZ)"};
  legend_text = {};
  hold on;
  for il = 1:size (cut_list, 1)
    cut = cut_list{il, 1};
    if (isempty (cut))
      continue;
    endif
    plot (cut_axis (cut.theta, rec.angle_unit), cut.pattern_db, cut_list{il, 2}, "LineWidth", 2);
    legend_text{end+1} = sprintf ("%s %s", rec.comp_names{cut_list{il, 3}}, cut_list{il, 4});
  endfor
  hold off;
  if (strcmp (rec.angle_unit, "/k0"))
    xlabel ("sin(Theta) [/k0]");
  else
    xlabel (sprintf ("Theta [%s]", rec.angle_unit));
  endif
  ylabel ("Normalized Pattern [dB]");
  title ("Far-Field Pattern Cuts");
  xlim (cut_axis (max_theta, rec.angle_unit) * [-1, 1]);
  ylim ([-dynamic_range, 3]);
  grid on;
  legend (legend_text, "Location", "south");

  ## 저장
  if (! isempty (png_file))
    print (png_file, "-dpng", "-r150");
  endif

endfunction


## ------------------------------------------------------------------------
## 보조 함수: 컷의 부호 있는 theta [deg] -> 선택한 단위의 가로축 값
## ------------------------------------------------------------------------
function ax = cut_axis (theta_deg, angle_unit)

  switch (angle_unit)
    case "rad"
      ax = deg2rad (theta_deg);
    case "/k0"
      ax = sind (theta_deg);
    otherwise
      ax = theta_deg;
  endswitch

endfunction
