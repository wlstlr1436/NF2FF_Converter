## ========================================================================
##  평면 근접장(Planar Near-Field) -> 원거리장(Far-Field) 변환
##  GNU Octave 전용, 벡터 변환 (직교 편파 2개) + 프로브 보정, 폴더 일괄 처리
##
##  필요 파일: parse_nfd_file.m, select_nfp_files.m, nf2ff_dft.m, vector_far_field.m,
##             ff_grid.m, ff_components.m, get_pattern_cuts.m, ff_store.m,
##             plot_nearfield.m, plot_farfield.m, nf2ff_setup.m, ffd_write.m  (같은 폴더)
##  입력 파일: data_folder 안의 .nfp.  같은 측정의 P1, P2 가 둘 다 있으면 P2 (Roll 스텝 2개),
##             P1 만 있으면 P1 (Roll 스텝 1개 = 한 편파만 변환)
##  결과     : ff_results (주파수 오름차순 구조체 배열, 필드는 ff_store.m 참고),
##             그림 <이름>_NF.png, <이름>_FF.png, export_ffd = 1 이면 P_<이름>.plr.ffd (현재 폴더)
## ========================================================================
clear; clc; close all;

## ========================================================================
##  0. 사용자 설정 (상단 변수)
## ========================================================================
##data_folder     = fullfile("E:","Near-Field_To_Far-Field","files_261116");  # .nfp 파일이 들어 있는 폴더 (하위 폴더는 보지 않음)
data_folder     = pwd;          # .nfp 파일이 들어 있는 폴더 (하위 폴더는 보지 않음)
coord_system    = "Theta-Phi";  # "kx-ky", "Azimuth-Elevation", "Alpha-Beta", "Theta-Phi"
angle_unit      = "deg";        # "deg", "rad", "/k0"  ("/k0" 은 kx-ky 에서만 가능)
field_component = "LHCP-RHCP";  # "Horizontal-Vertical", "Azimuth-Elevation", "Alpha-Beta", "LHCP-RHCP"
hpol_roll_override_deg = NaN;   # NaN 이면 헤더의 H-pol Roll 각도 사용, 숫자면 그 Roll 각도에서 프로브 E//X

## .ffd 내보내기 (Theta-Phi + LHCP-RHCP + deg 일 때만 지원.  다른 선택에서 export_ffd = 1 이면 오류로 중단)
export_ffd         = 1;             # 1: 원거리장 결과를 P_<입력 .nfp 이름>.plr.ffd 로 저장 (현재 폴더), 0: 저장 안 함
ffd_gain_mode      = "empirical";   # 이득 상수: "empirical" (경험식), "constant" (ffd_gain_offset_db), "relative" (Total 피크 0 dB)
ffd_gain_offset_db = NaN;           # ffd_gain_mode = "constant" 일 때 쓰는 이득 상수 [dB]

## 분석 설정 (기준 .ffd 꼬리말의 NFM Analysis Setup).  원거리장 격자 (DFT 범위) 와 부엽 표 (sll_on) 등을 여기서 바꾼다.
## 속성 전체와 기본값은 nf2ff_setup.m.  예)  setup.ff_dft_x_step = 1;   DFT 범위를 []로 두면 좌표계별 기본 격자
setup = nf2ff_setup ();

c = 299792458;                            # 광속 [m/s]

## 선택값 검사와 원거리장 격자 (파일과 무관하므로 한 번만 만든다)
validate (setup);                                                      # 지원하지 않는 분석 설정이면 오류
[axis1, axis2] = dft_axes (setup, coord_system);                       # DFT 범위 -> 격자 축 (범위 검사 포함)
ffg = ff_grid (coord_system, angle_unit, axis1, axis2);
[~, ~, comp_names] = ff_components (1, 1, 0, 0, field_component);      # field_component 값 검사

## .ffd 내보내기 검사: 지원하는 선택은 Theta-Phi + LHCP-RHCP + deg 뿐이다
if (export_ffd)
  if (! (strcmp (coord_system, "Theta-Phi") && strcmp (field_component, "LHCP-RHCP") && strcmp (angle_unit, "deg")))
    error ("main_nf2ff: .ffd export supports only Theta-Phi + LHCP-RHCP + deg (set export_ffd = 0 for other selections)");
  endif
  if (! any (strcmp (ffd_gain_mode, {"empirical", "constant", "relative"})))
    error ("main_nf2ff: unknown ffd_gain_mode '%s' (empirical, constant, relative)", ffd_gain_mode);
  endif
  if (strcmp (ffd_gain_mode, "constant") && ! (isscalar (ffd_gain_offset_db) && isfinite (ffd_gain_offset_db)))
    error ("main_nf2ff: ffd_gain_mode = \"constant\" needs a finite ffd_gain_offset_db");
  endif
endif

if (! exist (data_folder, "dir"))
  error ("main_nf2ff: data_folder not found: %s", data_folder);
endif
sel = select_nfp_files (data_folder);
if (isempty (sel))
  error ("main_nf2ff: no .nfp file in folder: %s", data_folder);
endif

printf ("============================================================\n");
printf (" Planar NF2FF (vector, probe-corrected)\n");
printf (" Folder      : %s (%d measurement(s))\n", data_folder, numel (sel));
printf (" Far-field   : %s, %s, %s\n", coord_system, angle_unit, field_component);
if (export_ffd)
  printf (" FFD export  : on, Th %g:%g:%g x Ph %g:%g:%g deg, gain %s\n", ...
          ffg.axis1(1), ffg.axis1(2) - ffg.axis1(1), ffg.axis1(end), ...
          ffg.axis2(1), ffg.axis2(2) - ffg.axis2(1), ffg.axis2(end), ffd_gain_mode);
else
  printf (" FFD export  : off\n");
endif
printf ("============================================================\n");

ff_results = [];                          # 주파수별 원거리장 결과 (구조체 배열, ff_store.m 참고)
n_err = 0;

for ig = 1:numel (sel)

  printf ("\n------------------------------------------------------------\n");
  printf (" [%d/%d] %s\n", ig, numel (sel), sel(ig).name);
  printf ("------------------------------------------------------------\n");

  t_start = time ();                      # 묶음 처리 시작 시각 (.ffd 머리말에 기록)

  ## 파일 하나가 잘못돼도 나머지 묶음은 계속 처리한다
  try

    ## ====================================================================
    ##  1. 측정 파일 파싱
    ## ====================================================================
    filename = sel(ig).path;

    [header, x_coords, y_coords, amplitude_data, phase_data] = parse_nfd_file (filename);

    frequency_hz = header.frequency_ghz * 1e9;
    wavelength = c / frequency_hz;
    k = 2 * pi / wavelength;

    ## 좌표 변환 (cm -> m)
    x_m = x_coords * 1e-2;
    y_m = y_coords * 1e-2;
    z0  = header.probe_distance_cm * 1e-2;          # 프로브 거리 [m]

    ## 스캔 영역과 유효 각도: theta = atan ((L - D) / (2 d))  (L: 스캔 길이, D: AUT 크기, d: 프로브 거리)
    Lx = x_m(end) - x_m(1);
    Ly = y_m(end) - y_m(1);
    valid_angle = rad2deg (min (atan ((Lx - header.aut_width_cm * 1e-2) / (2 * z0)), ...
                                atan ((Ly - header.aut_height_cm * 1e-2) / (2 * z0))));

    pol_names = {"HP", "VP", "LHCP", "RHCP"};
    printf (" File        : %s\n", sel(ig).file);
    printf (" Frequency   : %.3f GHz (lambda = %.2f mm)\n", header.frequency_ghz, wavelength * 1e3);
    printf (" Probe dist. : %.2f cm (%.2f lambda)\n", header.probe_distance_cm, z0 / wavelength);
    printf (" Probe       : %.3f x %.3f mm (W x H), H-pol roll = %g deg\n", ...
            header.probe_width_cm * 10, header.probe_height_cm * 10, header.hpol_roll_deg);
    printf (" Scan        : %d x %d pts, step %.2f cm (%.3f lambda)\n", ...
            numel (x_m), numel (y_m), x_coords(2) - x_coords(1), (x_m(2) - x_m(1)) / wavelength);
    printf (" AUT         : %.1f x %.1f cm, main pol = %s\n", ...
            header.aut_width_cm, header.aut_height_cm, pol_names{header.aut_main_pol + 1});
    printf (" Valid angle : +/-%.1f deg\n", valid_angle);

    ## ====================================================================
    ##  2. 복소 전기장 생성
    ## ====================================================================
    ## 프로브 E//X = H-pol Roll 각도 스텝, 프로브 E//Y = 그 외 Roll 스텝
    ## (두 스텝의 대응이 반대라면 hpol_roll_override_deg 로 E//X 가 되는 Roll 각도를 지정한다)
    ## 스텝이 하나뿐인 파일(P1)은 그 스텝의 편파 하나만 있다.
    hpol_roll = header.hpol_roll_deg;
    if (! isnan (hpol_roll_override_deg))
      hpol_roll = hpol_roll_override_deg;
    endif
    idx_x = find (header.roll_deg == hpol_roll, 1);
    idx_y = find (header.roll_deg != hpol_roll, 1);
    if (numel (header.roll_deg) >= 2 && (isempty (idx_x) || isempty (idx_y)))
      error ("main_nf2ff: file needs two roll steps (H-pol roll = %g deg and another one)", hpol_roll);
    endif
    if (isempty (idx_y))
      printf (" Roll map    : E//X = roll %g deg (single polarization)\n", header.roll_deg(idx_x));
    elseif (isempty (idx_x))
      printf (" Roll map    : E//Y = roll %g deg (single polarization)\n", header.roll_deg(idx_y));
    else
      printf (" Roll map    : E//X = roll %g deg, E//Y = roll %g deg\n", ...
              header.roll_deg(idx_x), header.roll_deg(idx_y));
    endif
    if ((isempty (idx_x) || isempty (idx_y)) && strcmp (field_component, "LHCP-RHCP"))
      error ("main_nf2ff: LHCP-RHCP needs both polarizations (single polarization file)");
    endif

    ## dB -> 선형 (20*log10 기준), deg -> rad.  측정하지 않은 편파는 []
    E_nf   = [];
    E_nf_y = [];
    if (! isempty (idx_x))
      E_nf   = 10 .^ (amplitude_data(:, :, idx_x) / 20) .* exp (1j * deg2rad (phase_data(:, :, idx_x)));
    endif
    if (! isempty (idx_y))
      E_nf_y = 10 .^ (amplitude_data(:, :, idx_y) / 20) .* exp (1j * deg2rad (phase_data(:, :, idx_y)));
    endif

    ## 근접장 피크와 가장자리 절단 레벨 (피크 대비)
    edge_mask = false (size (amplitude_data(:, :, 1)));
    edge_mask([1, end], :) = true;
    edge_mask(:, [1, end]) = true;

    if (! isempty (E_nf))
      peak_x_db = 20 * log10 (max (abs (E_nf(:))));
      edge_x_db = 20 * log10 (abs (E_nf(edge_mask))) - peak_x_db;
    endif
    if (! isempty (E_nf_y))
      peak_y_db = 20 * log10 (max (abs (E_nf_y(:))));
      edge_y_db = 20 * log10 (abs (E_nf_y(edge_mask))) - peak_y_db;
    endif

    if (! isempty (E_nf) && ! isempty (E_nf_y))
      printf (" NF peak     : E//X %.2f dB, E//Y %.2f dB (header Emax %.2f dB)\n", ...
              peak_x_db, peak_y_db, header.emax_db);
      printf (" NF edge     : E//X max %.1f / mean %.1f dB, E//Y max %.1f / mean %.1f dB (rel. to peak)\n", ...
              max (edge_x_db), mean (edge_x_db), max (edge_y_db), mean (edge_y_db));
    elseif (! isempty (E_nf))
      printf (" NF peak     : E//X %.2f dB (header Emax %.2f dB)\n", peak_x_db, header.emax_db);
      printf (" NF edge     : E//X max %.1f / mean %.1f dB (rel. to peak)\n", max (edge_x_db), mean (edge_x_db));
    else
      printf (" NF peak     : E//Y %.2f dB (header Emax %.2f dB)\n", peak_y_db, header.emax_db);
      printf (" NF edge     : E//Y max %.1f / mean %.1f dB (rel. to peak)\n", max (edge_y_db), mean (edge_y_db));
    endif

    ## ====================================================================
    ##  3. 근접장 -> 평면파 스펙트럼 (선택한 격자에서 직접 DFT) -> 프로브 보정 -> 벡터 원거리장
    ## ====================================================================
    Kx_ff = k * ffg.u;                  # 선택한 격자점의 (kx, ky) [rad/m], 가시영역 밖은 NaN
    Ky_ff = k * ffg.v;

    ## 기준 .ffd (PNFM FF-DFT) 와 같은 규약: 기준의 (kx, ky) 는 .nfp 데이터의 (ky, kx) 에 해당한다.
    ## 그래서 스펙트럼은 nf2ff_dft 의 KX, KY 인자 순서를 바꿔 (Ky_ff, Kx_ff) 점에서 구한다.
    ## 프로브 보정과 벡터 변환은 기준 좌표 (Kx_ff, Ky_ff) 그대로 쓴다.  같은 NF 데이터에서 기준 파일의 Total 이득
    ## 분포와 LHCP 위상이 일치함을 확인했다 (test_nf2ff.m T14).
    if (! isempty (E_nf))
      E_ff = nf2ff_dft (E_nf, x_m, y_m, z0, frequency_hz, Ky_ff, Kx_ff);
    endif
    if (! isempty (E_nf_y))
      E_ff_y = nf2ff_dft (E_nf_y, x_m, y_m, z0, frequency_hz, Ky_ff, Kx_ff);
    endif

    ## 한 편파만 측정한 파일: 없는 편파의 스펙트럼은 0 으로 둔다 (가시영역 밖의 NaN 은 그대로 유지)
    if (isempty (E_nf))
      E_ff = 0 * E_ff_y;
    elseif (isempty (E_nf_y))
      E_ff_y = 0 * E_ff;
    endif

    [E_theta, E_phi] = vector_far_field (E_ff, E_ff_y, Kx_ff, Ky_ff, frequency_hz, ...
                                         header.probe_width_cm * 1e-2, ...
                                         header.probe_height_cm * 1e-2);

    ## 선택한 전계 성분 2개 (E1 = x편파 쪽, E2 = y편파 쪽)
    [E1, E2, comp_names] = ff_components (E_theta, E_phi, ffg.u, ffg.v, field_component);

    ## 한 편파만 측정한 파일: 측정한 편파 쪽 성분(E//X -> E1, E//Y -> E2)만 유효하다
    if (isempty (E_nf_y))
      E2(:) = NaN;
    elseif (isempty (E_nf))
      E1(:) = NaN;
    endif

    ## ====================================================================
    ##  4. 패턴 컷 추출 (표시각 이내에서 두 성분 중 큰 쪽의 피크 기준으로 정규화)
    ## ====================================================================
    max_theta = 60;                        # 최대 표시 각도 [deg]

    in_view = ffg.theta <= max_theta;
    ref_max = max ([abs(E1(in_view)); abs(E2(in_view))]);

    ## E1 의 컷 = e_plane (phi=0), h_plane (phi=90),  E2 의 컷 = e_plane_cx, h_plane_cx.  없는 성분은 []
    e_plane = [];  h_plane = [];  e_plane_cx = [];  h_plane_cx = [];
    if (! all (isnan (E1(:))))
      [e_plane, h_plane] = get_pattern_cuts (E1, ffg.theta, max_theta, ref_max, ffg.h_from_row);
    endif
    if (! all (isnan (E2(:))))
      [e_plane_cx, h_plane_cx] = get_pattern_cuts (E2, ffg.theta, max_theta, ref_max, ffg.h_from_row);
    endif

    ## 주파수별 결과 구조체에 저장 (필드 설명은 ff_store.m)
    rec.name            = sel(ig).name;
    rec.file            = sel(ig).file;
    rec.variant         = sel(ig).variant;
    rec.frequency_hz    = frequency_hz;
    rec.frequency_ghz   = header.frequency_ghz;
    if (isempty (E_nf_y))
      rec.pol_measured  = "E//X";
    elseif (isempty (E_nf))
      rec.pol_measured  = "E//Y";
    else
      rec.pol_measured  = "E//X+E//Y";
    endif
    rec.coord_system    = coord_system;
    rec.angle_unit      = angle_unit;
    rec.field_component = field_component;
    rec.axis1           = ffg.axis1;
    rec.axis2           = ffg.axis2;
    rec.disp1           = ffg.disp1;
    rec.disp2           = ffg.disp2;
    rec.label1          = ffg.label1;
    rec.label2          = ffg.label2;
    rec.theta           = ffg.theta;
    rec.phi             = ffg.phi;
    rec.E_theta         = E_theta;
    rec.E_phi           = E_phi;
    rec.comp_names      = comp_names;
    rec.E_comp1         = E1;
    rec.E_comp2         = E2;
    rec.ref_max         = ref_max;
    rec.e_plane         = e_plane;
    rec.h_plane         = h_plane;
    rec.e_plane_cx      = e_plane_cx;
    rec.h_plane_cx      = h_plane_cx;
    rec.max_theta       = max_theta;
    rec.valid_angle_deg = valid_angle;
    rec.header          = header;
    ff_results = ff_store (ff_results, rec);

    ## ====================================================================
    ##  5. 결과 시각화 (근접장과 원거리장을 따로 그린다)
    ## ====================================================================
    dynamic_range = 40;                    # 동적 범위 [dB]

    plot_nearfield (E_nf, E_nf_y, x_m, y_m, sel(ig).name, dynamic_range, [sel(ig).name, "_NF.png"]);
    plot_farfield (rec, max_theta, dynamic_range, [sel(ig).name, "_FF.png"]);

    ## ====================================================================
    ##  6. 주요 결과 출력
    ## ====================================================================
    printf ("------------------------------------------------------------\n");
    printf (" Far-field %s (%s), display +/-%g deg, 0 dB = max of both components\n", ...
            field_component, coord_system, max_theta);
    comp_list = {E1, E2};
    cut_e = {e_plane, e_plane_cx};
    cut_h = {h_plane, h_plane_cx};
    for ic = 1:2
      if (isempty (cut_e{ic}))
        printf ("   %-11s: not measured\n", comp_names{ic});
        continue;
      endif
      amp = abs (comp_list{ic});
      amp(! in_view) = NaN;
      [amp_pk, i_pk] = max (amp(:));
      printf ("   %-11s: peak %6.1f dB at theta = %.2f, phi = %.1f deg | HPBW %.2f (phi=0), %.2f (phi=90) deg\n", ...
              comp_names{ic}, 20 * log10 (amp_pk / ref_max), ffg.theta(i_pk), ffg.phi(i_pk), ...
              cut_e{ic}.hpbw, cut_h{ic}.hpbw);
    endfor

    ## ====================================================================
    ##  6-1. ffd 파일 내보내기 (export_ffd = 1).  Theta-Phi + LHCP-RHCP 의 ff_results 레코드를 그대로 쓴다
    ##       (LHCP-RHCP 는 두 편파가 필요해서 한 편파뿐인 묶음은 2번 섹션에서 이미 오류로 건너뛴다)
    ## ====================================================================
    if (export_ffd)
      [~, ffd_stem] = fileparts (sel(ig).file);
      ffd_name = ["P_", ffd_stem, ".plr.ffd"];
      gain_offset_db = ffd_write (ffd_name, sel(ig).path, header, x_coords, y_coords, rec, setup, ...
                                  ffd_gain_mode, ffd_gain_offset_db, t_start, time ());
      printf (" FFD export  : %s (%d x %d pts)\n", ffd_name, numel (rec.axis1), numel (rec.axis2));
      if (strcmp (ffd_gain_mode, "empirical"))
        printf (" Gain offset : %.3f dB (empirical, verified at 22.0/22.5 GHz only)\n", gain_offset_db);
      else
        printf (" Gain offset : %.3f dB (%s)\n", gain_offset_db, ffd_gain_mode);
      endif
    endif

  catch err
    n_err++;
    printf (" ERROR %s: %s\n", sel(ig).file, err.message);
  end_try_catch

endfor

## ========================================================================
##  7. 결과 정리 (추후 "Farfield 결과정리 코드"를 이 자리에 병합)
##     ff_results(i) : 주파수 오름차순 구조체 배열.  필드 목록은 ff_store.m 머리말 참고
##                     예) [ff_results.frequency_ghz],  ff_results(2).E_comp1
## ========================================================================
printf ("\n============================================================\n");
printf (" ff_results  : %d record(s), sorted by frequency\n", numel (ff_results));
for i = 1:numel (ff_results)
  printf ("   %2d  %9.4f GHz  %s (%s)\n", i, ff_results(i).frequency_ghz, ff_results(i).name, ff_results(i).file);
endfor
if (n_err > 0)
  printf (" Errors      : %d measurement(s) (see messages above)\n", n_err);
endif
printf (" Figures     : <name>_NF.png, <name>_FF.png\n");
if (export_ffd)
  printf (" FFD files   : P_<file>.plr.ffd\n");
endif
printf ("============================================================\n");
