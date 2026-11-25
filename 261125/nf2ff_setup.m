## ========================================================================
##  nf2ff_setup.m
##  NFM 분석 설정 클래스 (기준 .ffd 꼬리말의 "NFM Analysis Setup" 항목을 그대로 담는다)
##
##  setup = nf2ff_setup ()
##
##  속성 이름은 벤더 항목명을 snake_case 로 옮긴 것이고, 기본값은 기준 설정(붙여넣은 값) 그대로이다.
##  값 클래스이므로 복사본을 바꿔도 원본은 변하지 않는다 (묶음마다 파일 이름 등을 덮어써도 안전).
##  값은 main_nf2ff.m 상단에서  setup.속성 = 값;  형태로 바꾼다
##  (이 파일을 고친 뒤에는 Octave 가 옛 정의를 쓰지 않도록  clear classes  가 필요할 수 있다).
##
##  속성의 사용 방식
##    활성       ff_dft_x_*, ff_dft_y_*   원거리장 격자 (ff_grid) 와 .ffd 가 같은 값을 쓴다.  [] 이면 좌표계별 기본 격자
##               sll_on                   1: .ffd 의 부엽 표 3종 계산,  0: 0 으로 채움
##    선택 연동  ff_coordinate_system, ff_angle_unit, ff_comp_*, gain_*, use_main_nf, use_cross_nf,
##               saving_file_name, main_nf_data_file, cross_nf_data_file
##               ffd_write 가 .ffd 를 쓸 때 선택값/실제 파일로 덮어쓴다 (여기 값은 기본값일 뿐)
##    기록 전용  나머지.  꼬리말에 그대로 기록한다.  구현이 하지 않는 동작을 고르면 (validate) 오류
##
##  메서드
##    validate (setup)                        지원하지 않는 동작 선택을 오류로 막는다
##    [axis1, axis2] = dft_axes (setup, coord_system)
##                                            DFT 범위를 격자 축 [deg] 로 바꾼다 (범위 검사 포함)
## ========================================================================
classdef nf2ff_setup

  properties
    ## ---- 저장 / 입력 파일 ----
    saving_file_name            = fullfile(pwd,"P_Temp_01_01_P2");    # Saving File Name
    save_format_sequential      = 1;                                  # Save Format(Sequential)
    use_main_nf                 = 1;                                  # Use Main  NF (0:not use, 1:use)
    use_cross_nf                = 1;                                  # Use Cross NF (0:not use, 1:use)
    main_nf_data_file           = fullfile(pwd,"Temp_01_01_P2.nfp");  # Main NF Data File
    cross_nf_data_file          = fullfile(pwd,"Temp_01_01_P2.nfp");  # Cross NF Data File

    ## ---- 근접장 해석 ----
    apply_tie_scan              = 0;     # Apply Tie Scan of NF (0:not use, 1:use)
    nf_analysis_type            = 0;     # NF Analysis Type (0:Planar, 1:Cylindrical, 2:Spherical)
    probe_compensation_method   = 0;     # Probe Compensation Method (0:Theory, 1:User defined, 2:No)
    probe_component_application = 1;     # Probe Component Application (0:Direct, 1:x/y/z)
    probe_user_pattern_file     = '*';   # User Defined Radiation Pattern File of Probe
    change_probe_measurement_radius = 0; # Change Probe Masurement Radius (0:No, 1:Yes)
    probe_measurement_radius_cm = 0;     # Probe Masurement Radius from Rotation Center [cm]
    nf_norm_position            = 1;     # NF Normalization Position (0:Off, 1:Auto(Max Value))
    nf_norm_x_cm                = 0;     # NF Normalization Position X [cm]
    nf_norm_y_cm                = 0;     # NF Normalization Position Y [cm]

    ## ---- 원거리장 ----
    ff_on                       = 1;     # Far-Field(FF) On (0:Off, 1:On)
    ff_method                   = 1;     # FF Method (0:FFT, 1:DFT)
    ff_coordinate_system        = 3;     # FF Coordinate System (0:kx-ky, 1:Az-El, 2:Al-Be, 3:Th-Ph)
    ff_angle_unit               = 0;     # FF Angle Unit (0:[deg], 1:[rad], 2:[/k0])

    ff_fft_data_dimension       = 128;   # FF-FFT Data Dimension
    ff_fft_az_start             = 0;     # FF-FFT : Az start
    ff_fft_az_stop              = 0;     # FF-FFT : Az stop
    ff_fft_az_step              = 1;     # FF-FFT : Az step
    ff_fft_save_x_start         = -90;   # FF-FFT Save : X Start
    ff_fft_save_x_stop          = 90;    # FF-FFT Save : X Stop
    ff_fft_save_y_start         = -90;   # FF-FFT Save : Y Start
    ff_fft_save_y_stop          = 90;    # FF-FFT Save : Y Stop

    ff_dft_x_start              = -90;   # FF-DFT : X start  (Theta-Phi 에서는 Theta [deg])
    ff_dft_x_stop               = 90;    # FF-DFT : X stop
    ff_dft_x_step               = 0.5;   # FF-DFT : X step
    ff_dft_y_start              = -90;   # FF-DFT : Y start  (Theta-Phi 에서는 Phi [deg])
    ff_dft_y_stop               = 90;    # FF-DFT : Y stop
    ff_dft_y_step               = 1;     # FF-DFT : Y step

    ## ---- 계산할 원거리장 성분 (Calculation FF Components) ----
    ff_comp_hor                 = 1;
    ff_comp_ver                 = 1;
    ff_comp_az                  = 1;
    ff_comp_el                  = 1;
    ff_comp_alpha               = 1;
    ff_comp_beta                = 1;
    ff_comp_lhcp                = 1;
    ff_comp_rhcp                = 1;
    ff_comp_theta               = 1;
    ff_comp_phi                 = 1;

    ## ---- 정규화 ----
    ff_norm_on                  = 0;     # FF Norm. On (0:Off, 1:On)
    ff_norm_option              = 0;     # FF Norm. Option (0:Max, 1:Option Value)
    ff_norm_option_value_db     = 0;     # FF Norm. Option Value [dB]

    ## ---- 피크 이득 계산 (FF Peak Gain Calculation) ----
    peak_gain_power_error_db    = 0.01;  # Peak Gain : Power Error Boundary [dB]
    peak_gain_angle_error_deg   = 0.01;  # Peak Gain : Angle Error Boundary [deg]
    gain_hor                    = 1;
    gain_ver                    = 1;
    gain_az                     = 1;
    gain_el                     = 1;
    gain_alpha                  = 1;
    gain_beta                   = 1;
    gain_lhcp                   = 1;
    gain_rhcp                   = 1;
    gain_theta                  = 0;
    gain_phi                    = 0;

    ## ---- 빔폭 계산 (FF Beamwidth Calculation) ----
    bw_level_db                 = -3;    # FF Beamwidth Level [dB]
    bw_power_error_db           = 0.01;  # BW : Power Error Boundary [dB]
    bw_angle_error_deg          = 0.01;  # BW : Angle Error Boundary [deg]
    bw_hor                      = 0;
    bw_ver                      = 0;
    bw_az                       = 0;
    bw_el                       = 0;
    bw_alpha                    = 0;
    bw_beta                     = 0;
    bw_lhcp                     = 0;
    bw_rhcp                     = 0;
    bw_theta                    = 0;
    bw_phi                      = 0;

    ## ---- 부엽 레벨 계산 (FF Side Lobe Level Cal.) ----
    sll_on                      = 1;     # FF Side Lobe Level Cal. On (0:Off, 1:On)
    sll_power_error_db          = 0;     # SLL : Power Error Boundary [dB]
    sll_angle_error_deg         = 0;     # SLL : Angle Error Boundary [deg]

    ## ---- 주평면 컷 / SatCom ----
    main_plane_cut              = 0;     # Main Plane Cut (0:Off, 1:On)
    main_plane_dft_step_deg     = 0.1;   # DFT Step [deg]
    main_plane_max_angle_zero   = 0;     # Max. Angle Zero (0:No, 1:Yes)
    main_plane_x_start_deg      = 0;     # X Start [deg]
    main_plane_x_stop_deg       = 0;     # X Stop  [deg]
    main_plane_y_start_deg      = 0;     # Y Start [deg]
    main_plane_y_stop_deg       = 0;     # Y Stop  [deg]
    satcom_spec                 = 0;     # SatCom Spec (0:Off, 1:On)
  endproperties

  methods

    ## ------------------------------------------------------------------
    ## 지원하지 않는 동작 선택 검사.  이 구현이 실제로 하는 동작은 아래 값뿐이다.
    ## 다른 값을 고르면 하지 않은 일을 했다고 .ffd 에 기록하게 되므로 즉시 오류로 막는다.
    ## ------------------------------------------------------------------
    function validate (obj)

      req = {"ff_on",                           1, "Far-Field(FF) On";
             "ff_method",                       1, "FF Method (DFT)";
             "nf_analysis_type",                0, "NF Analysis Type (Planar)";
             "apply_tie_scan",                  0, "Apply Tie Scan of NF";
             "probe_compensation_method",       0, "Probe Compensation Method (Theory)";
             "probe_component_application",     1, "Probe Component Application (x/y/z)";
             "change_probe_measurement_radius", 0, "Change Probe Measurement Radius";
             "ff_norm_on",                      0, "FF Norm. On (relative output: ffd_gain_mode = ""relative"" in main_nf2ff)";
             "main_plane_cut",                  0, "Main Plane Cut";
             "satcom_spec",                     0, "SatCom Spec"};
      for i = 1:rows (req)
        if (! isequal (obj.(req{i, 1}), req{i, 2}))
          error ("nf2ff_setup: %s must be %d (setup.%s); other values are not supported", ...
                 req{i, 3}, req{i, 2}, req{i, 1});
        endif
      endfor

      ## 빔폭 계산은 지원하지 않는다 (BW 플래그는 모두 0)
      bw = {obj.bw_hor, obj.bw_ver, obj.bw_az, obj.bw_el, obj.bw_alpha, ...
            obj.bw_beta, obj.bw_lhcp, obj.bw_rhcp, obj.bw_theta, obj.bw_phi};
      if (! all (cellfun (@(x) isequal (x, 0), bw)))
        error ("nf2ff_setup: Beamwidth calculation is not supported (setup.bw_* must be 0)");
      endif

      if (! (isscalar (obj.sll_on) && any (obj.sll_on == [0, 1])))
        error ("nf2ff_setup: setup.sll_on must be 0 or 1");
      endif

    endfunction

    ## ------------------------------------------------------------------
    ## DFT 범위 (start, stop, step) -> 격자 축 [deg] (행벡터).
    ##   세 값이 모두 [] 이면 [] 를 돌려준다 (ff_grid 가 좌표계별 기본 격자를 쓴다).
    ##   범위는 get_pattern_cuts 가 가운데 점을 0 으로 가정하므로 0 을 가운데로 하는 대칭 격자(홀수 점)여야 하고,
    ##   Theta-Phi 는 Y 끝값이 +90 이어야 한다 (둘째 컷을 마지막 행(phi = 90)에서 뽑는다).
    ## ------------------------------------------------------------------
    function [axis1, axis2] = dft_axes (obj, coord_system)

      rng  = {obj.ff_dft_x_start, obj.ff_dft_x_stop, obj.ff_dft_x_step;
              obj.ff_dft_y_start, obj.ff_dft_y_stop, obj.ff_dft_y_step};
      name = {"X", "Y"};
      ax   = {[], []};

      for i = 1:2
        a = rng{i, 1};
        b = rng{i, 2};
        d = rng{i, 3};
        if (isempty (a) && isempty (b) && isempty (d))
          continue;                                # 기본 격자
        endif
        if (! (isscalar (a) && isscalar (b) && isscalar (d) && isfinite (a) && isfinite (b) && isfinite (d)))
          error ("nf2ff_setup: DFT %s start/stop/step must be finite scalars (or all [])", name{i});
        endif
        if (d <= 0 || b <= a)
          error ("nf2ff_setup: DFT %s range needs step > 0 and stop > start", name{i});
        endif
        n = round ((b - a) / d) + 1;
        if (abs ((b - a) / d - (n - 1)) > 1e-9)
          error ("nf2ff_setup: DFT %s range (stop - start) must be a multiple of step", name{i});
        endif
        if (mod (n, 2) != 1 || abs (a + b) > 1e-9 * max (1, abs (b)))
          error ("nf2ff_setup: DFT %s range must be symmetric about 0 with an odd number of points", name{i});
        endif
        ax{i} = a + (0:n-1) * d;                   # 누적 오차 없이 등간격
      endfor

      if (strcmp (coord_system, "Theta-Phi") && ! isempty (ax{2}) && abs (ax{2}(end) - 90) > 1e-9)
        error ("nf2ff_setup: Theta-Phi needs the DFT Y stop (Phi) to be 90");
      endif

      axis1 = ax{1};
      axis2 = ax{2};

    endfunction

  endmethods

endclassdef
