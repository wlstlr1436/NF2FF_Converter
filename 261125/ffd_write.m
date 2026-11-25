## ========================================================================
##  ffd_write.m
##  원거리장 결과 (Theta-Phi 격자의 LHCP/RHCP) 를 PNFM FFD 형식의 .ffd 파일로 저장
##
##  gain_offset_db = ffd_write (ffd_file, nfp_file, header, x_coords, y_coords, rec, setup, ...
##                              gain_mode, gain_offset_user_db, t_start, t_stop)
##
##  입력:
##    ffd_file            - 저장할 파일 이름 (예: "P_Temp_01_01_P2.plr.ffd".  상대 경로면 현재 폴더)
##    nfp_file            - 변환에 쓴 입력 .nfp 파일 경로 (꼬리말의 헤더 사본, System Cal 값, 파일 경로 줄에 사용)
##    header              - parse_nfd_file 이 읽은 헤더 구조체 (frequency_ghz, probe_distance_cm, roll_deg)
##    x_coords, y_coords  - 스캔 좌표 벡터 [cm]  (머리말의 데이터 점 수와 축 범위)
##    rec                 - 원거리장 결과 레코드 (ff_store.m 참고).  Theta-Phi + LHCP-RHCP 만 지원한다
##                          (axis1 = Theta, axis2 = Phi, E_comp1 = LHCP, E_comp2 = RHCP.
##                           행렬은 Naxis2 x Naxis1, 전방 반구 밖은 NaN)
##    setup               - nf2ff_setup 객체 (꼬리말의 분석 설정부)
##    gain_mode           - 이득 상수 방식  "empirical", "constant", "relative"
##    gain_offset_user_db - gain_mode = "constant" 일 때 쓰는 이득 상수 [dB]
##    t_start, t_stop     - 해석 시작/종료 시각 (time () 값, 머리말 2번째 줄에 기록)
##
##  출력:
##    gain_offset_db      - 실제로 쓴 이득 상수 [dB]  (기록한 dB 값 = 20*log10|E| + gain_offset_db)
##
##  파일 구조 (기준 .ffd 와 같은 줄 구성.  줄 끝은 CRLF)
##    1~66줄            머리말: 시각/경로, 피크 이득 표, 빔폭 표, 부엽 표 3종, NFM 주요 변수, Gain Pattern 3줄,
##                      Data File Format / No of Th / No of Ph, 열 이름
##    데이터            Th Ph LHCP[dB] RHCP[dB] LHCP[deg] RHCP[deg] Total[dB] (Theta 바깥 루프, Phi 안쪽 루프,
##                      전방 반구 밖은 -200 dB, 0 deg)
##    꼬리말            분석 설정부 (setup 에서 생성) + 입력 .nfp 의 헤더 사본 (바이트 그대로, 줄 끝 공백만 제거)
##
##  이득 상수 C (기록한 dB = 20*log10|E| + C)
##    "empirical"  C = 31.726 + (.nfp 헤더의 System Cal [dB]) / 2.  기준 .ffd 2개에서 0.001 dB 이내로 맞췄지만
##                 근거를 확인하지 못했고 두 조건(22.0 / 22.5 GHz, OEWG-WR34, 프로브 거리 6 cm)에서만 검증했다
##    "constant"   C = gain_offset_user_db
##    "relative"   C = -(Total 최대값 dB)  (Total 피크가 0 dB)
##
##  머리말 표 규칙 (기준 .ffd 2개로 확인한 것)
##    피크 이득 표      Tot 행 = Total 최대점,  LHCP 행 = LHCP 최대점,  RHCP 행 = RHCP 최대점
##                      AR = 20 log10 ((|L|+|R|)/||L|-|R||) (LHCP 우세면 음수),  TA = (위상L - 위상R)/2 를 (-90, 90] 로 감음
##    Peak Sidelobe     8-이웃 극대 중 전역 피크를 뺀 최대 (피크 대비 dB)
##    Main-plane kx     피크의 Phi 줄 (Theta 방향) 위 1차원 극대와 양 끝점 중 피크를 뺀 최대
##    Main-plane ky     피크의 Theta 줄 (Phi 방향) 위에서 같은 규칙
##    setup.sll_on = 0 이면 부엽 표 3종을 0 으로 채운다.  빔폭 표는 기준 파일과 같이 항상 0 이다
## ========================================================================
function gain_offset_db = ffd_write (ffd_file, nfp_file, header, x_coords, y_coords, rec, setup, ...
                                     gain_mode, gain_offset_user_db, t_start, t_stop)

  eol = "\r\n";                      # 줄 끝 문자 (CRLF).  바꾸려면 이 한 곳만 고친다

  ## 이득 경험식 상수 (gain_mode = "empirical").  기준 .ffd 2개 (22.0 GHz, 22.5 GHz) 에서 우리 계산값과 기준 dBi 의
  ## 차이 C 를 맞춘 식  C = gain_c0_db + (System Cal [dB]) / 2  의 상수이다.
  gain_c0_db = 31.726;

  ## ----------------------------------------------------------------------
  ## 입력 검사
  ## ----------------------------------------------------------------------
  if (! (strcmp (rec.coord_system, "Theta-Phi") && iscell (rec.comp_names) && numel (rec.comp_names) == 2 ...
         && strcmp (rec.comp_names{1}, "LHCP") && strcmp (rec.comp_names{2}, "RHCP")))
    error ("ffd_write: only Theta-Phi + LHCP-RHCP can be written");
  endif

  th_axis = rec.axis1(:).';          # Theta [deg]
  ph_axis = rec.axis2(:).';          # Phi [deg]
  E_L = rec.E_comp1;                 # LHCP (행 = Phi, 열 = Theta)
  E_R = rec.E_comp2;                 # RHCP
  [n_ph, n_th] = size (E_L);
  if (n_th != numel (th_axis) || n_ph != numel (ph_axis) || ! isequal (size (E_R), size (E_L)))
    error ("ffd_write: field size does not match the grid axes");
  endif
  if (n_th < 2 || n_ph < 2)
    error ("ffd_write: the grid needs at least 2 points on each axis");
  endif

  ## 입력 .nfp 의 헤더 사본 (꼬리말용) 과 System Cal 값
  [nfd_lines, sys_cal_db] = ffd_read_nfd_header (nfp_file);

  ## ----------------------------------------------------------------------
  ## 이득 상수 C, 기록할 값 (dB, deg).  전방 반구 밖 (NaN) 은 -200 dB, 0 deg 로 채운다
  ## ----------------------------------------------------------------------
  vis = ! isnan (E_L) & ! isnan (E_R);
  L0 = 20 * log10 (abs (E_L));                       # 이득 상수를 더하기 전 [dB]
  R0 = 20 * log10 (abs (E_R));
  T0 = 10 * log10 (10 .^ (L0 / 10) + 10 .^ (R0 / 10));

  switch (gain_mode)
    case "empirical"
      if (isnan (sys_cal_db))
        error ("ffd_write: 'System Cal. [dB]' not found in the .nfp header (needed for gain_mode = \"empirical\")");
      endif
      gain_offset_db = gain_c0_db + sys_cal_db / 2;
    case "constant"
      if (! (isscalar (gain_offset_user_db) && isfinite (gain_offset_user_db)))
        error ("ffd_write: gain_mode = \"constant\" needs a finite ffd_gain_offset_db");
      endif
      gain_offset_db = gain_offset_user_db;
    case "relative"
      gain_offset_db = -max (T0(vis));               # Total 피크가 0 dB 가 되도록
    otherwise
      error ("ffd_write: unknown gain_mode '%s' (empirical, constant, relative)", gain_mode);
  endswitch

  L_dB = max (L0 + gain_offset_db, -200);            # 진폭 0 (-Inf dB) 방지
  R_dB = max (R0 + gain_offset_db, -200);
  T_dB = 10 * log10 (10 .^ (L_dB / 10) + 10 .^ (R_dB / 10));
  L_deg = rad2deg (angle (E_L));
  R_deg = rad2deg (angle (E_R));
  L_dB(! vis) = -200;
  R_dB(! vis) = -200;
  T_dB(! vis) = -200;
  L_deg(! vis) = 0;
  R_deg(! vis) = 0;

  ## ----------------------------------------------------------------------
  ## 피크 이득 표와 부엽 표 3종.  피크는 파일 순서 (Theta 바깥, Phi 안쪽 = 행렬의 열 우선 순서) 에서
  ## 처음 나오는 최대점이다.  성분 순서는 Total, LHCP, RHCP
  ## ----------------------------------------------------------------------
  M = {T_dB, L_dB, R_dB};
  ipk = zeros (1, 3);
  for ic = 1:3
    [~, ipk(ic)] = max (M{ic}(:));
  endfor

  pk_name = {"Tot=LH+RHCP", "LHCP", "RHCP"};
  sl_name = {"Tot=LH+RH/G_T", "LHCP/G_LH", "RHCP/G_RH"};
  row_pk = cell (1, 3);              # 피크 이득 표
  row_sl = cell (1, 3);              # Peak Sidelobe 표
  row_kx = cell (1, 3);              # Main-plane kx 표
  row_ky = cell (1, 3);              # Main-plane ky 표

  for ic = 1:3
    Mc = M{ic};
    [i_row, i_col] = ind2sub ([n_ph, n_th], ipk(ic));
    th = th_axis(i_col);
    ph = ph_axis(i_row);
    pk = Mc(i_row, i_col);

    ## 피크 이득 표: [Tot], LHCP, RHCP, RHCP/LHCP, 방향 6개, Th, Ph, AR, TA, P_Err, A_Err
    [ar, ta] = ffd_ar_ta (E_L(i_row, i_col), E_R(i_row, i_col));
    vals = [L_dB(i_row, i_col), R_dB(i_row, i_col), R_dB(i_row, i_col) - L_dB(i_row, i_col), ...
            ffd_dirs(th, ph), th, ph, ar, ta, 0, 0];
    if (ic == 1)
      row_pk{ic} = ffd_row (pk_name{ic}, [T_dB(i_row, i_col), vals]);
    else
      row_pk{ic} = ffd_row (pk_name{ic}, vals, repmat ("-", 1, 13));
    endif

    ## 부엽 표 3종.  점은 [행, 열] 이고 0 이면 해당 점이 없다.  setup.sll_on = 0 이면 모두 0 으로 채운다
    pt_sl = [0, 0];
    pt_kx = [0, 0];
    pt_ky = [0, 0];
    if (setup.sll_on == 1)
      k = ffd_sidelobe_2d (Mc, vis, ipk(ic));
      if (k > 0)
        [pt_sl(1), pt_sl(2)] = ind2sub ([n_ph, n_th], k);
      endif
      k = ffd_sidelobe_1d (Mc(i_row, :).', vis(i_row, :).', i_col);       # 피크의 Phi 줄 (Theta 방향)
      if (k > 0)
        pt_kx = [i_row, k];
      endif
      k = ffd_sidelobe_1d (Mc(:, i_col), vis(:, i_col), i_row);           # 피크의 Theta 줄 (Phi 방향)
      if (k > 0)
        pt_ky = [k, i_col];
      endif
    endif
    row_sl{ic} = ffd_sl_row (sl_name{ic}, Mc, pk, pt_sl, th_axis, ph_axis);
    row_kx{ic} = ffd_sl_row (sl_name{ic}, Mc, pk, pt_kx, th_axis, ph_axis);
    row_ky{ic} = ffd_sl_row (sl_name{ic}, Mc, pk, pt_ky, th_axis, ph_axis);
  endfor

  ## ----------------------------------------------------------------------
  ## 머리말 (1~66줄)
  ## ----------------------------------------------------------------------
  ffd_abs = make_absolute_filename (ffd_file);
  [d_dir, d_nm] = fileparts (ffd_abs);               # d_nm = "P_<이름>.plr" (.ffd 를 뗀 것)
  [~, d_base] = fileparts (d_nm);                    # ".plr" 도 뗀 이름
  ts_start = [strftime("%m/%d/%y", localtime (t_start)), "   ", strftime("%H:%M:%S", localtime (t_start))];
  ts_stop  = [strftime("%m/%d/%y", localtime (t_stop)), "   ", strftime("%H:%M:%S", localtime (t_stop))];
  nx = numel (x_coords);
  ny = numel (y_coords);
  dx = x_coords(2) - x_coords(1);
  dy = y_coords(2) - y_coords(1);

  hl = {};
  hl{end+1} = repmat ("=", 1, 191);
  hl{end+1} = sprintf (" PNFM FFD Version=2.41 : Start= %s ~ Stop= %s", ts_start, ts_stop);
  hl{end+1} = sprintf (" PNFM-FFD File= %s %s %s", fullfile (d_dir, d_nm), d_nm, d_base);
  hl{end+1} = repmat ("=", 1, 191);
  hl{end+1} = " Planar Near-Field Measurement : Far-Field Analysis Result : PNFM-FF-DFT : kx ky Az El Al Be Th Ph";
  hl{end+1} = repmat ("=", 1, 221);
  hl{end+1} = "    Gain       Tot[dBi]     LHCP[dBi]    RHCP[dBi]  RHCP/LHCP[dB]   kx[deg]      ky[deg]      Az[deg]      El[deg]      Al[deg]      Be[deg]      Th[deg]      Ph[deg]      AR[dB]       TA[deg]     P_Err[dB]   A_Err[deg]";
  hl{end+1} = repmat ("-", 1, 221);
  hl(end+1:end+3) = row_pk;
  hl{end+1} = "* Note: AR=Axial Ratio, TA=Tilt Angle of Polarization, P_Err=Power Error Boundary, A_Err=Angle Error Boundary";

  hl{end+1} = repmat ("=", 1, 286);
  hl{end+1} = "  Beamwidth    Level[dB]     kx[deg]      ky[deg]      Az[deg]      El[deg]      Al[deg]      Be[deg]     kx-1[deg]    kx-2[deg]    ky-1[deg]    ky-2[deg]    Az-1[deg]    Az-2[deg]    El-1[deg]    El-2[deg]    Al-1[deg]    Al-2[deg]    Be-1[deg]    Be-2[deg]    P_Err[dB]   A_Err[deg]";
  hl{end+1} = repmat ("-", 1, 286);
  bw_row = ffd_row ("*", zeros (1, 21));             # 빔폭 계산은 하지 않는다 (기준 파일도 0)
  hl(end+1:end+3) = {bw_row, bw_row, bw_row};
  hl{end+1} = "* Note: P_err=Power Error Boundary, A_Err=Angle Error Boundary";

  hl{end+1} = repmat ("=", 1, 156);
  hl{end+1} = "  Peak";
  hl{end+1} = "  Sidelobe     Level[dB]     kx[deg]      ky[deg]      Az[deg]      El[deg]      Al[deg]      Be[deg]      Th[deg]      Ph[deg]    P_Err[deg]   A_Err[deg]";
  hl{end+1} = repmat ("-", 1, 156);
  hl(end+1:end+3) = row_sl;
  hl{end+1} = "* Note: P_err=Power Error Boundary, A_Err=Angle Error Boundary";

  hl{end+1} = repmat ("=", 1, 156);
  hl{end+1} = "  Main-plane : kx";
  hl{end+1} = "  Sidelobe     Level[dB]     kx[deg]      ky[deg]      Az[deg]      El[deg]      Al[deg]      Be[deg]      Th[deg]      Ph[deg]    P_Err[deg]   A_Err[deg]";
  hl{end+1} = repmat ("-", 1, 156);
  hl(end+1:end+3) = row_kx;
  hl{end+1} = "* Note: P_err=Power Error Boundary, A_Err=Angle Error Boundary";

  hl{end+1} = repmat ("=", 1, 156);
  hl{end+1} = "  Main-plane : ky";
  hl{end+1} = "  Sidelobe     Level[dB]     kx[deg]      ky[deg]      Az[deg]      El[deg]      Al[deg]      Be[deg]      Th[deg]      Ph[deg]    P_Err[deg]   A_Err[deg]";
  hl{end+1} = repmat ("-", 1, 156);
  hl(end+1:end+3) = row_ky;
  hl{end+1} = "* Note: P_err=Power Error Boundary, A_Err=Angle Error Boundary";

  hl{end+1} = repmat ("=", 1, 100);
  hl{end+1} = " Main Parameters of NFM";
  hl{end+1} = " NFM Scan Surface Shape = Plane";
  hl{end+1} = ["   Frequency  [GHz]=", ffd_f(header.frequency_ghz, 12, 5)];
  hl{end+1} = ["   Meas. Radius[cm]=", ffd_f(0, 12, 5), " : AUT Radius[cm]=", ffd_f(0, 12, 5), ...
               " : Probe-AUT Dist.[cm]=", ffd_f(header.probe_distance_cm, 12, 5), ...
               " : AUT Position[cm]=", ffd_f(0, 12, 5)];
  for nm = {"Hor", "Ver"}                            # 두 편파 모두 같은 .nfp 이다 (Roll 스텝 2개가 들어 있는 파일)
    hl{end+1} = ["   ", nm{1}, "-NF File=", nfp_file];
    hl{end+1} = sprintf ("     Data No. : X = %5d Y = %5d", nx, ny);
    hl{end+1} = ["     X-Axis Range  [cm] : start=", ffd_f(x_coords(1), 12, 5), " stop=", ffd_f(x_coords(end), 12, 5), ...
                 " step=", ffd_f(dx, 12, 5)];
    hl{end+1} = ["     Y-Axis  Range [cm] : start=", ffd_f(y_coords(1), 12, 5), " stop=", ffd_f(y_coords(end), 12, 5), ...
                 " step=", ffd_f(dy, 12, 5)];
  endfor
  hl{end+1} = repmat ("=", 1, 119);

  gp_name = {"Total", "LHCP", "RHCP"};               # Gain Pattern 3줄 (500칸 고정폭)
  for ic = 1:3
    s = ["Far-Field : Gain Pattern( GP ) ", gp_name{ic}, " Gain [dBi] =", ffd_f(M{ic}(ipk(ic)), 12, 5), ...
         " Norm.Val [dB] =", ffd_f(0, 12, 5)];
    hl{end+1} = [s, repmat(" ", 1, 500 - numel (s))];
  endfor
  hl{end+1} = repmat ("=", 1, 119);
  hl{end+1} = sprintf ("Data File Format =%3d", 1);
  hl{end+1} = sprintf ("No of Th[deg] =%4d", n_th);
  hl{end+1} = sprintf ("No of Ph[deg] =%4d", n_ph);
  hl{end+1} = repmat ("=", 1, 119);
  hl{end+1} = "   Th[deg]          Ph[deg]          LHCP[dB]         RHCP[dB]         LHCP[deg]        RHCP[deg]        Total[dB]        ";

  ## ----------------------------------------------------------------------
  ## 데이터 블록: Theta 바깥 루프, Phi 안쪽 루프 (= 행렬 (Naxis2 x Naxis1) 의 열 우선 순서)
  ## ----------------------------------------------------------------------
  [TH, PH] = meshgrid (th_axis, ph_axis);
  D = [TH(:), PH(:), L_dB(:), R_dB(:), L_deg(:), R_deg(:), T_dB(:)];
  txt_data = ffd_data_text (D, eol);

  ## ----------------------------------------------------------------------
  ## 꼬리말: 분석 설정부 (setup 에서 생성) + 입력 .nfp 의 헤더 사본
  ##   setup 의 선택 연동 속성은 실제 선택값과 파일로 덮어쓴다 (setup 자체는 바뀌지 않는다: 값 클래스)
  ## ----------------------------------------------------------------------
  st = setup;
  st.saving_file_name = fullfile (d_dir, d_base);
  st.use_main_nf = 1;
  st.use_cross_nf = 1;
  st.main_nf_data_file = nfp_file;
  st.cross_nf_data_file = nfp_file;
  st.ff_coordinate_system = 3;                       # Th-Ph
  st.ff_angle_unit = 0;                              # deg
  comp_list = {"hor", "ver", "az", "el", "alpha", "beta", "lhcp", "rhcp", "theta", "phi"};
  for i = 1:numel (comp_list)
    is_sel = double (any (strcmp (comp_list{i}, {"lhcp", "rhcp"})));
    st.(["ff_comp_", comp_list{i}]) = is_sel;
    st.(["gain_", comp_list{i}]) = is_sel;
  endfor
  st.ff_dft_x_start = th_axis(1);                    # 실제 격자 (setup 범위가 [] 이면 기본 격자) 를 기록
  st.ff_dft_x_stop  = th_axis(end);
  st.ff_dft_x_step  = th_axis(2) - th_axis(1);
  st.ff_dft_y_start = ph_axis(1);
  st.ff_dft_y_stop  = ph_axis(end);
  st.ff_dft_y_step  = ph_axis(2) - ph_axis(1);

  dv.nx = nx;                                        # 설정부의 NF 점 수 (M-NF / C-NF 범위) 와 교차편파 포함 여부
  dv.ny = ny;
  dv.cross = double (numel (header.roll_deg) >= 2);

  sa = repmat ("*", 1, 80);
  ## 65409번째 줄: 기준 파일에서 변하지 않는 시각 문자열 줄 (한글 요일은 CP949 "월요일")
  ver_line = ["NFM Analysis Setup Version=2.4  12:00:00 A1P1  ", char([191, 249, 191, 228, 192, 207]), ", 00 1 0001"];
  fl = [{sa; ver_line; sa}; ffd_footer_lines(st, dv); nfd_lines(:)];

  ## ----------------------------------------------------------------------
  ## 파일 쓰기 (바이트 단위: CP949 한글이 들어 있는 헤더 사본도 그대로 기록)
  ## ----------------------------------------------------------------------
  hl = cellfun (@(x) [x, eol], hl, "UniformOutput", false);
  fl = cellfun (@(x) [x, eol], fl, "UniformOutput", false);
  txt_head = [hl{:}];
  txt_tail = [fl{:}];

  fid = fopen (ffd_file, "wb");
  if (fid == -1)
    error ("ffd_write: cannot open file for writing: %s", ffd_file);
  endif
  fwrite (fid, txt_head, "uint8");
  fwrite (fid, txt_data, "uint8");
  fwrite (fid, txt_tail, "uint8");
  fclose (fid);

endfunction


## ------------------------------------------------------------------------
## 보조 함수: 입력 .nfp 의 헤더 사본 줄들과 System Cal [dB] 값
##   헤더 사본 = "PNFM-NFD Version" 줄 바로 앞의 '=' 줄부터 "NFM Setup End" 줄까지.  줄 끝 공백(CR 포함)만 제거한다
##   regexp 는 CP949 바이트가 섞이면 오류가 나므로 쓰지 않는다 (parse_nfd_file 과 같은 이유)
## ------------------------------------------------------------------------
function [nfd_lines, sys_cal_db] = ffd_read_nfd_header (nfp_file)

  fid = fopen (nfp_file, "r");
  if (fid == -1)
    error ("ffd_write: cannot open .nfp file: %s", nfp_file);
  endif
  content = fread (fid, Inf, "uint8=>char").';
  fclose (fid);

  lines   = ostrsplit (content, "\n");
  n_lines = numel (lines);

  i_ver = 0;
  i_end = 0;
  for i = 1:n_lines
    if (i_ver == 0 && ! isempty (strfind (lines{i}, "PNFM-NFD Version")))
      i_ver = i;
    endif
    if (! isempty (strfind (lines{i}, "NFM Setup End")))
      i_end = i;
      break;
    endif
  endfor
  if (i_ver < 2 || i_end == 0)
    error ("ffd_write: NFD header ('PNFM-NFD Version' ... 'NFM Setup End') not found in %s", nfp_file);
  endif

  nfd_lines = cell (1, i_end - i_ver + 2);
  for i = i_ver - 1:i_end
    nfd_lines{i - i_ver + 2} = deblank (lines{i});
  endfor

  ## System Cal [dB]: "System Cal. [dB]=   13.51224" 형태의 줄
  sys_cal_db = NaN;
  for i = i_ver:i_end
    k = strfind (lines{i}, "System Cal. [dB]");
    if (! isempty (k))
      rest = lines{i}(k(1):end);
      j = strfind (rest, "=");
      if (! isempty (j))
        tmp = sscanf (rest(j(1) + 1:end), "%f", 1);
        if (! isempty (tmp))
          sys_cal_db = tmp;
        endif
      endif
      break;
    endif
  endfor

endfunction


## ------------------------------------------------------------------------
## 보조 함수: 데이터 블록 문자열 (N x 7 행렬 -> 한 줄에 7개, 숫자 하나는 17칸)
##   숫자 서식은 기준 파일의 E17.8 이다:  "  -.90000000E+002" = 공백 2칸 + 부호(또는 공백) + ".dddddddd" + "E" + 부호 + 3자리 지수
##   (앞의 0 을 생략하고 가수는 0.1 이상 1 미만, 0 은 ".00000000E+000").  행렬 단위 sprintf 로 한꺼번에 만든다
## ------------------------------------------------------------------------
function txt = ffd_data_text (D, eol)

  ax = abs (D);
  nz = ax > 0;
  e  = zeros (size (D));
  m  = zeros (size (D));
  e(nz) = floor (log10 (ax(nz))) + 1;
  m(nz) = ax(nz) ./ 10 .^ e(nz);

  ## 부동소수점 오차로 가수가 [0.1, 1) 을 벗어난 경우 보정
  hi = nz & (m >= 1);
  e(hi) += 1;
  m(hi) /= 10;
  lo = nz & (m < 0.1);
  e(lo) -= 1;
  m(lo) *= 10;

  m8 = round (m * 1e8);                              # 가수 8자리 (반올림)
  carry = m8 >= 1e8;                                 # 반올림으로 1.00000000 이 되면 올림
  m8(carry) = 1e7;
  e(carry) += 1;

  sg = 32 * ones (size (D));                         # 부호 문자: 공백(32) 또는 '-'(45)
  sg(D < 0 & nz) = 45;

  A = zeros (21, rows (D));                          # 필드마다 [부호; 가수; 지수] 를 세로로 쌓는다
  for k = 1:7
    A(3*k - 2, :) = sg(:, k).';
    A(3*k - 1, :) = m8(:, k).';
    A(3*k, :)     = e(:, k).';
  endfor

  fmt = [repmat("  %c.%08dE%+04d", 1, 7), eol];
  txt = sprintf (fmt, A);

endfunction


## ------------------------------------------------------------------------
## 보조 함수: Fortran 의 Fw.d 서식 (앞의 0 생략, 우측 정렬).  0.2424 -> ".24240", -0.15491 -> "-.15491"
## ------------------------------------------------------------------------
function s = ffd_f (x, w, d)

  s = sprintf ("%.*f", d, x + 0);                    # x + 0 : -0 을 0 으로
  if (all (s(s >= "0" & s <= "9") == "0"))
    s = strrep (s, "-", "");                         # 반올림해서 0 이 되는 음수는 부호를 뗀다
  endif
  if (strncmp (s, "0.", 2))
    s = s(2:end);
  elseif (strncmp (s, "-0.", 3))
    s = ["-", s(3:end)];
  endif
  s = sprintf ("%*s", w, s);

endfunction


## ------------------------------------------------------------------------
## 보조 함수: 머리말 표의 한 줄 = 라벨 (13칸 좌측 정렬) + [lead] + 값마다 F13.5
## ------------------------------------------------------------------------
function s = ffd_row (label, vals, lead)

  if (nargin < 3)
    lead = "";
  endif
  f = cell (1, numel (vals));
  for i = 1:numel (vals)
    f{i} = ffd_f (vals(i), 13, 5);
  endfor
  s = [sprintf("%-13s", label), lead, f{:}];

endfunction


## ------------------------------------------------------------------------
## 보조 함수: 부엽 표의 한 줄 (점이 없으면 0 으로 채움).  값 = 피크 대비 레벨, 방향 6개, Th, Ph, P_Err, A_Err
## ------------------------------------------------------------------------
function s = ffd_sl_row (label, Mc, pk, pt, th_axis, ph_axis)

  if (pt(1) == 0)
    s = ffd_row (label, zeros (1, 11));
  else
    th = th_axis(pt(2));
    ph = ph_axis(pt(1));
    s = ffd_row (label, [Mc(pt(1), pt(2)) - pk, ffd_dirs(th, ph), th, ph, 0, 0]);
  endif

endfunction


## ------------------------------------------------------------------------
## 보조 함수: (Th, Ph) -> 방향 [kx, ky, Az, El, Al, Be] [deg]  (u = sinTh cosPh, v = sinTh sinPh, w = cosTh)
## ------------------------------------------------------------------------
function d = ffd_dirs (th, ph)

  u = sind (th) .* cosd (ph);
  v = sind (th) .* sind (ph);
  w = cosd (th);
  d = [asind(u), asind(v), atan2d(u, w), asind(v), asind(u), atan2d(v, w)];

endfunction


## ------------------------------------------------------------------------
## 보조 함수: 한 점의 LHCP, RHCP 복소 전계 -> 축비 AR [dB] (LHCP 우세면 음수) 와 기울기 각 TA [deg]
## ------------------------------------------------------------------------
function [ar, ta] = ffd_ar_ta (EL, ER)

  Lm = abs (EL);
  Rm = abs (ER);
  if (Lm == Rm)
    ar = 999.99999;                                  # 선형편파 (AR 무한대) 는 큰 값으로 제한 (기준에 사례 없음)
  else
    ar = min (20 * log10 ((Lm + Rm) / abs (Lm - Rm)), 999.99999);
  endif
  if (Lm > Rm)
    ar = -ar;
  endif
  ta = mod ((angle (EL) - angle (ER)) / 2 * 180 / pi + 90, 180) - 90;   # (-90, 90] 로 감음

endfunction


## ------------------------------------------------------------------------
## 보조 함수: Peak Sidelobe = 8-이웃 극대 중 전역 피크 (선형 인덱스 ip) 를 뺀 최대점의 선형 인덱스 (없으면 0)
##   Mc : 성분의 dB 행렬 (행 = Phi, 열 = Theta),  vis : 가시영역 (logical 행렬)
## ------------------------------------------------------------------------
function k = ffd_sidelobe_2d (Mc, vis, ip)

  P = -Inf (rows (Mc) + 2, columns (Mc) + 2);
  P(2:end-1, 2:end-1) = Mc;
  is_lm = vis;
  for dr = -1:1
    for dc = -1:1
      if (dr == 0 && dc == 0)
        continue;
      endif
      is_lm = is_lm & (Mc >= P(2+dr:end-1+dr, 2+dc:end-1+dc));
    endfor
  endfor
  is_lm(ip) = false;
  cand = find (is_lm);
  if (isempty (cand))
    k = 0;
    return;
  endif
  [~, j] = max (Mc(cand));                           # 같은 값이면 파일 순서로 처음 점
  k = cand(j);

endfunction


## ------------------------------------------------------------------------
## 보조 함수: Main-plane 표의 부엽 = 컷 (열벡터 v) 위의 1차원 극대와 양 끝점 중 피크 위치 (ipk) 를 뺀 최대점의 위치
##   (없으면 0).  극대 = 가시영역에서 양쪽 이웃 이상이고 한쪽 이웃보다는 큰 점.  양 끝점은 가시영역이면 항상 후보
## ------------------------------------------------------------------------
function k = ffd_sidelobe_1d (v, valid, ipk)

  n  = numel (v);
  vl = -Inf (n, 1);                                  # 왼쪽 이웃 (비가시영역이면 -Inf)
  vl(2:n) = v(1:n-1);
  vl([false; ! valid(1:n-1)]) = -Inf;
  vr = -Inf (n, 1);                                  # 오른쪽 이웃
  vr(1:n-1) = v(2:n);
  vr([! valid(2:n); false]) = -Inf;

  is_lm = valid & (v >= vl) & (v >= vr) & ((v > vl) | (v > vr));
  is_lm([1, n]) = valid([1, n]);
  is_lm(ipk) = false;
  cand = find (is_lm);
  if (isempty (cand))
    k = 0;
    return;
  endif
  [~, j] = max (v(cand));
  k = cand(j);

endfunction


## ------------------------------------------------------------------------
## 보조 함수: 꼬리말 분석 설정부 (기준 .ffd 의 NFM Analysis Setup 217줄 중 65411줄 이후, 열 1 = 줄 서식, 열 2 = 값의 출처)
##   열 2 가 ""  : 고정 문구,  "@이름" : dv.이름 (NF 점 수 등),  그 외 : st 의 속성 이름
## ------------------------------------------------------------------------
function fl = ffd_footer_lines (st, dv)

  sa = repmat ("*", 1, 80);
  sb = repmat ("-", 1, 80);

  tpl = {
      "Saving File Name    = %s"                                      , "saving_file_name";
      "  Save Format(Sequential)= %g"                                 , "save_format_sequential";
      sb                                                              , "";
      "Use Main  NF(0:not use, 1:use) =%g"                            , "use_main_nf";
      "Use Cross NF(0:not use, 1:use) =%g"                            , "use_cross_nf";
      sb                                                              , "";
      "Main NF Data File   =%s"                                       , "main_nf_data_file";
      "  M-NF : X Start  = 1"                                         , "";
      "  M-NF : X Stop   = %g"                                        , "@nx";
      "  M-NF : X Step   = 1"                                         , "";
      "  M-NF : Y Start  = 1"                                         , "";
      "  M-NF : Y Stop   = %g"                                        , "@ny";
      "  M-NF : Y Step   = 1"                                         , "";
      "  Use Cross-Pol. in File =%g"                                  , "@cross";
      sb                                                              , "";
      "Cross NF Data File  =%s"                                       , "cross_nf_data_file";
      "  C-NF : X Start  = 1"                                         , "";
      "  C-NF : X Stop   = %g"                                        , "@nx";
      "  C-NF : X Step   = 1"                                         , "";
      "  C-NF : Y Start  = 1"                                         , "";
      "  C-NF : Y Stop   = %g"                                        , "@ny";
      "  C-NF : Y Step   = 1"                                         , "";
      "  Use Cross-Pol. in File =%g"                                  , "@cross";
      sb                                                              , "";
      "Apply Tie Scan of NF (0:not use, 1:use) = %g"                  , "apply_tie_scan";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      sb                                                              , "";
      "NF Analysis Type(0:Planar, 1:Cylindrical, 2:Spherical) =%g"    , "nf_analysis_type";
      sb                                                              , "";
      "Probe Compensation Method (0:Theory, 1:User defined, 2:No) =%g", "probe_compensation_method";
      "Probe Component Application (0:Direct, 1:x/y/z) = %g"          , "probe_component_application";
      "User Defined Radiation Pattern File of Probe = %s"             , "probe_user_pattern_file";
      "Change Probe Masurement Radius (0:No, 1:Yes) = %g"             , "change_probe_measurement_radius";
      "  Probe Masurement Radius from Rotation Center [cm] = %g"      , "probe_measurement_radius_cm";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      sb                                                              , "";
      "NF Normalization Position (0:Off, 1:Auto(Max Value)) =%g"      , "nf_norm_position";
      "  X [cm]= %g"                                                  , "nf_norm_x_cm";
      "  Y [cm] = %g"                                                 , "nf_norm_y_cm";
      sa                                                              , "";
      "Far-Field(FF) On (0:Off, 1:On) =%g"                            , "ff_on";
      "FF Method (0:FFT, 1:DFT)       =%g"                            , "ff_method";
      sb                                                              , "";
      "FF Coordinate System (0:kx-ky, 1:Az-El, 2:Al-Be, 3:Th-Ph) =%g" , "ff_coordinate_system";
      "FF Angle Unit (0:[deg], 1:[rad], 2:[/k0]) =%g"                 , "ff_angle_unit";
      sb                                                              , "";
      "FF-FFT Data Dimension =%g"                                     , "ff_fft_data_dimension";
      "FF-FFT : Az start =%g"                                         , "ff_fft_az_start";
      "FF-FFT : Az stop  =%g"                                         , "ff_fft_az_stop";
      "FF-FFT : Az step  =%g"                                         , "ff_fft_az_step";
      "FF-FFT Save Limit Region"                                      , "";
      "FF-FFT Save : X Start =%g"                                     , "ff_fft_save_x_start";
      "FF-FFT Save : X Stop  =%g"                                     , "ff_fft_save_x_stop";
      "FF-FFT Save : Y Start =%g"                                     , "ff_fft_save_y_start";
      "FF-FFT Save : Y Stop  =%g"                                     , "ff_fft_save_y_stop";
      sb                                                              , "";
      "FF-DFT : X start =%g"                                          , "ff_dft_x_start";
      "FF-DFT : X stop  =%g"                                          , "ff_dft_x_stop";
      "FF-DFT : X step  =%g"                                          , "ff_dft_x_step";
      "FF-DFT : Y start =%g"                                          , "ff_dft_y_start";
      "FF-DFT : Y stop  =%g"                                          , "ff_dft_y_stop";
      "FF-DFT : Y step  =%g"                                          , "ff_dft_y_step";
      sb                                                              , "";
      "Calculation FF Components"                                     , "";
      "FF Hor   Comp. =%g"                                            , "ff_comp_hor";
      "FF Ver   Comp. =%g"                                            , "ff_comp_ver";
      "FF Az    Comp. =%g"                                            , "ff_comp_az";
      "FF El    Comp. =%g"                                            , "ff_comp_el";
      "FF Alpha Comp. =%g"                                            , "ff_comp_alpha";
      "FF Beta  Comp. =%g"                                            , "ff_comp_beta";
      "FF LHCP  Comp. =%g"                                            , "ff_comp_lhcp";
      "FF RHCP  Comp. =%g"                                            , "ff_comp_rhcp";
      "FF Theta Comp. =%g"                                            , "ff_comp_theta";
      "FF Phi   Comp. =%g"                                            , "ff_comp_phi";
      sb                                                              , "";
      "FF Norm. On (0:Off, 1:On) =%g"                                 , "ff_norm_on";
      "FF Norm. Option (0:Max, 1:Option Value) =%g"                   , "ff_norm_option";
      "FF Norm. Option Value [dB] =%g"                                , "ff_norm_option_value_db";
      sb                                                              , "";
      "FF Peak Gain Calculation"                                      , "";
      "Peak Gain : Power Error Boundary [dB] =%g"                     , "peak_gain_power_error_db";
      "Peak Gain : Angle Error Boundary [deg]=%g"                     , "peak_gain_angle_error_deg";
      "Gain Hor   =%g"                                                , "gain_hor";
      "Gain Ver   =%g"                                                , "gain_ver";
      "Gain Az    =%g"                                                , "gain_az";
      "Gain El    =%g"                                                , "gain_el";
      "Gain Alpha =%g"                                                , "gain_alpha";
      "Gain Beta  =%g"                                                , "gain_beta";
      "Gain LHCP  =%g"                                                , "gain_lhcp";
      "Gain RHCP  =%g"                                                , "gain_rhcp";
      "Gain Theta =%g"                                                , "gain_theta";
      "Gain Phi   =%g"                                                , "gain_phi";
      sb                                                              , "";
      "FF Beamwidth Calculation"                                      , "";
      "FF Beamwidth Level      [dB] =%g"                              , "bw_level_db";
      "BW : Power Error Boundary [dB] =%g"                            , "bw_power_error_db";
      "BW : Angle Error Boundary [deg]=%g"                            , "bw_angle_error_deg";
      "BW Hor   =%g"                                                  , "bw_hor";
      "BW Ver   =%g"                                                  , "bw_ver";
      "BW Az    =%g"                                                  , "bw_az";
      "BW El    =%g"                                                  , "bw_el";
      "BW Alpha =%g"                                                  , "bw_alpha";
      "BW Beta  =%g"                                                  , "bw_beta";
      "BW LHCP  =%g"                                                  , "bw_lhcp";
      "BW RHCP  =%g"                                                  , "bw_rhcp";
      "BW Theta =%g"                                                  , "bw_theta";
      "BW Phi   =%g"                                                  , "bw_phi";
      sb                                                              , "";
      "FF Side Lobe Level Cal. On (0:Off, 1:On) = %g"                 , "sll_on";
      "SLL : Power Error Boundary [dB] = %g"                          , "sll_power_error_db";
      "SLL : Angle Error Boundary [deg]= %g"                          , "sll_angle_error_deg";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      sa                                                              , "";
      "Main Plane Cut (0:Off, 1:On) =%g"                              , "main_plane_cut";
      "  DFT Step [deg] = %g"                                         , "main_plane_dft_step_deg";
      "  Max. Angle Zero (0:No, 1:Yes) = %g"                          , "main_plane_max_angle_zero";
      "  X Start [deg]  = %g"                                         , "main_plane_x_start_deg";
      "    Stop  [deg]  = %g"                                         , "main_plane_x_stop_deg";
      "  Y Start [deg]  = %g"                                         , "main_plane_y_start_deg";
      "    Stop  [deg]  = %g"                                         , "main_plane_y_stop_deg";
      "SatCom Spec (0:Off, 1:On) = %g"                                , "satcom_spec";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      sa                                                              , "";
      "MARS On (0:Off, 1:On) =0"                                      , "";
      "  N Margin         =0"                                         , "";
      "  AUT Center Position from Rotation Center (0:No, 1:Yes) = 0"  , "";
      "    - X [cm] = 0"                                              , "";
      "    - Y [cm] = 0"                                              , "";
      "    - Z [cm] = 0"                                              , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      sa                                                              , "";
      "Back-Projection(BP) On (0:Off, 1:On) =0"                       , "";
      "BP Method (0:FFT, 1:DFT)          =0"                          , "";
      sb                                                              , "";
      "BP Surface Shape (0:Plane, 1:Cylinder, 2:Sphere) =0"           , "";
      "BP X  Position Unit (0:[cm],1:[wavelength]) =0"                , "";
      "BP Y  Position Unit (0:[cm],1:[wavelength]) =0"                , "";
      sb                                                              , "";
      "BP-FFT Data Dimension =128"                                    , "";
      "BP-FFT : Az start =0"                                          , "";
      "BP-FFT : Az stop  =0"                                          , "";
      "BP-FFT : Az step  =1"                                          , "";
      "BP-FFT Save Limit Region"                                      , "";
      "BP-FFT Save : X Start =-30.24"                                 , "";
      "BP-FFT Save : X Stop  =30.72"                                  , "";
      "BP-FFT Save : Y Start =-30.24"                                 , "";
      "BP-FFT Save : Y Stop  =30.72"                                  , "";
      sb                                                              , "";
      "BP-DFT : X start =-90"                                         , "";
      "BP-DFT : X stop  =90"                                          , "";
      "BP-DFT : X step  =1"                                           , "";
      "BP-DFT : Y start =-90"                                         , "";
      "BP-DFT : Y stop  =90"                                          , "";
      "BP-DFT : Y step  =1"                                           , "";
      sb                                                              , "";
      "BP Z-axis Distance [cm] =0"                                    , "";
      "BP Radius [cm] =0"                                             , "";
      sb                                                              , "";
      "Calculation BP Components"                                     , "";
      "BP X     Comp. =0"                                             , "";
      "BP Y     Comp. =0"                                             , "";
      "BP LHCP  Comp. =0"                                             , "";
      "BP RHCP  Comp. =0"                                             , "";
      sb                                                              , "";
      "BP Norm. On (0:Off, 1:On) =1"                                  , "";
      "BP Norm. Option (0:Max, 1:Option Value) =0"                    , "";
      "BP Norm. Option Value [dB] =0"                                 , "";
      sb                                                              , "";
      "BP Position Offset"                                            , "";
      "BP X Offset =0"                                                , "";
      "BP Y Offset =0"                                                , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      "  Reserved"                                                    , "";
      sa                                                              , "";
      "End of NFM Analysis Setup Version=2.4"                         , "";
      sa                                                              , "";
  };

  fl = cell (rows (tpl), 1);
  for i = 1:rows (tpl)
    key = tpl{i, 2};
    if (isempty (key))
      fl{i} = tpl{i, 1};
    elseif (key(1) == "@")
      fl{i} = sprintf (tpl{i, 1}, dv.(key(2:end)));
    else
      fl{i} = sprintf (tpl{i, 1}, st.(key));
    endif
  endfor

endfunction
