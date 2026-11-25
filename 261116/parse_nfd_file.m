## ========================================================================
##  parse_nfd_file.m
##  PNFM-NFD (.nfp / .nfd) 평면 근접장 측정 파일 파싱
##
##  [header, x_coords, y_coords, amplitude_data, phase_data] = parse_nfd_file (filename)
##
##  입력:
##    filename       - 측정 파일 경로
##
##  출력:
##    header         - 헤더 정보 구조체
##                       .frequency_ghz      측정 주파수 [GHz]
##                       .probe_distance_cm  프로브-AUT 거리 [cm]
##                       .probe_width_cm     프로브 개구 폭 [cm]
##                       .probe_height_cm    프로브 개구 높이 [cm]
##                       .hpol_roll_deg      프로브가 수평편파(E//X)가 되는 Roll 각도 [deg]
##                       .aut_width_cm       AUT 개구 폭 [cm]
##                       .aut_height_cm      AUT 개구 높이 [cm]
##                       .aut_main_pol       AUT 주편파 (0:HP, 1:VP, 2:LHCP, 3:RHCP)
##                       .roll_deg           각 Roll 스텝의 Roll 각도 (1 x 스텝 수) [deg]
##                       .emax_db            첫 번째 진폭 블록의 Emax [dB]  (검증용)
##                       .emax_x_cm, .emax_y_cm   Emax 위치 [cm]            (검증용)
##    x_coords       - X 좌표 행벡터 [cm]
##    y_coords       - Y 좌표 행벡터 [cm]
##    amplitude_data - 진폭 [dB],  크기 Ny x Nx x (Roll 스텝 수)  (스텝이 1개면 Ny x Nx)
##    phase_data     - 위상 [deg], 크기 Ny x Nx x (Roll 스텝 수)  (스텝이 1개면 Ny x Nx)
##
##  파일 형식 메모 (실제 .nfp 파일 기준):
##    - 줄 끝은 CRLF 이고 한글은 CP949 이다.
##      Octave 의 regexp (strsplit 도 내부에서 사용) 는 UTF-8 모드로 동작해서 CP949 바이트가
##      섞인 문자열에서 오류가 나므로, 여기서는 ostrsplit / strfind / sscanf 만 사용한다.
##    - 헤더는 "NFM Setup End" 줄에서 끝난다.
##    - 그 뒤로 Roll 스텝마다 [진폭 블록, 위상 블록] 쌍이 이어진다.
##      블록 구성: "Para ... Roll = 값" 줄, "Power[dB] Emax=..." 줄,
##                 "X[cm]-Y[cm]  x1 x2 ..." 줄, 이어서 Y 행들 (각 행의 첫 열이 Y 좌표)
##    - 데이터 행은 Y 행 x X 열 순서이므로 amplitude_data(iy, ix, 스텝) 로 저장한다.
## ========================================================================
function [header, x_coords, y_coords, amplitude_data, phase_data] = parse_nfd_file (filename)

  ## ----------------------------------------------------------------------
  ## 파일 전체를 바이트 단위로 읽는다 (CP949 한글이 있어도 문제없이 읽힘)
  ## ----------------------------------------------------------------------
  fid = fopen (filename, "r");
  if (fid == -1)
    error ("parse_nfd_file: cannot open file: %s", filename);
  endif
  content = fread (fid, Inf, "uint8=>char").';
  fclose (fid);

  ## 줄 단위로 분리 (CRLF 의 CR 은 아래 strtrim 이 제거한다)
  ## strsplit 은 내부에서 regexp 를 쓰기 때문에 CP949 바이트가 있으면 오류가 난다.
  ## Octave 고유 함수인 ostrsplit 은 regexp 를 쓰지 않아 안전하다.
  lines   = ostrsplit (content, "\n");
  n_lines = numel (lines);

  ## ----------------------------------------------------------------------
  ## 헤더 정보 초기화 (찾지 못하면 NaN 으로 남는다)
  ## ----------------------------------------------------------------------
  header = struct ();
  header.frequency_ghz     = NaN;
  header.probe_distance_cm = NaN;
  header.probe_width_cm    = NaN;
  header.probe_height_cm   = NaN;
  header.hpol_roll_deg     = NaN;
  header.aut_width_cm      = NaN;
  header.aut_height_cm     = NaN;
  header.aut_main_pol      = NaN;
  header.emax_db           = NaN;
  header.emax_x_cm         = NaN;
  header.emax_y_cm         = NaN;

  ## ----------------------------------------------------------------------
  ## 헤더 파싱: "NFM Setup End" 줄까지 한 줄씩 키워드를 찾는다
  ## ----------------------------------------------------------------------
  idx_data = 0;
  for i = 1:n_lines
    line = strtrim (lines{i});

    if (! isempty (strfind (line, "NFM Setup End")))
      idx_data = i + 1;                       # 데이터 구간 시작 줄
      break;
    endif

    if (! isempty (strfind (line, "Meas. Freq.[GHz]")))
      header.frequency_ghz = get_after (line, "=");
    elseif (! isempty (strfind (line, "Dist. between Probe")))
      header.probe_distance_cm = get_after (line, "=");
    elseif (! isempty (strfind (line, "H-pol Roll Angle")))
      header.hpol_roll_deg = get_after (line, "=");
    elseif (! isempty (strfind (line, "AUT Width")))
      header.aut_width_cm = get_after (line, "=");
    elseif (! isempty (strfind (line, "AUT Height")))
      header.aut_height_cm = get_after (line, "=");
    elseif (! isempty (strfind (line, "AUT Main Pol")))
      header.aut_main_pol = get_after (line, "=");
    elseif (! isempty (strfind (line, "Probe Aperture Size")) && i + 2 <= n_lines)
      ## 이 줄 바로 다음 두 줄이 "- Width [cm] = 값", "- Height [cm] = 값"
      header.probe_width_cm  = get_after (lines{i+1}, "=");
      header.probe_height_cm = get_after (lines{i+2}, "=");
    endif
  endfor

  if (idx_data == 0)
    error ("parse_nfd_file: 'NFM Setup End' line not found (not a PNFM-NFD file?)");
  endif

  ## 변환에 꼭 필요한 헤더 값이 빠졌는지 확인
  required = {"frequency_ghz", "probe_distance_cm", "probe_width_cm", ...
              "probe_height_cm", "hpol_roll_deg", "aut_width_cm", "aut_height_cm", ...
              "aut_main_pol"};
  for i = 1:numel (required)
    if (isnan (header.(required{i})))
      error ("parse_nfd_file: header item not found: %s", required{i});
    endif
  endfor

  ## ----------------------------------------------------------------------
  ## 데이터 파싱: "X[cm]-Y[cm]" 줄이 나오면 한 블록(Y 행들)을 읽는다
  ## ----------------------------------------------------------------------
  blocks_data = {};          # 각 블록의 (Y x X) 행렬
  blocks_roll = [];          # 각 블록의 Roll 각도
  x_coords    = [];
  y_coords    = [];
  roll_now    = NaN;

  i = idx_data;
  while (i <= n_lines)
    line = strtrim (lines{i});

    if (strncmp (line, "Para", 4))
      ## 예: "Para -1: Port -1: LP: Roll = 90.00000"
      roll_now = get_after (line, "Roll =");

    elseif (! isempty (strfind (line, "Emax=")) && isnan (header.emax_db))
      ## 예: "Power[dB] Emax= -20.1 [dB] -79.5 [deg] X[cm]= 1.92 Y[cm]= 1.92"
      header.emax_db   = get_after (line, "Emax=");
      header.emax_x_cm = get_after (line, "X[cm]=");
      header.emax_y_cm = get_after (line, "Y[cm]=");

    elseif (strncmp (line, "X[cm]-Y[cm]", 11))
      x_blk = sscanf (line(12:end), "%f").';          # X 좌표 행벡터
      rows  = [];
      j = i + 1;
      while (j <= n_lines)
        v = sscanf (lines{j}, "%f").';
        if (numel (v) != numel (x_blk) + 1)           # 숫자 행이 아니면 블록 끝
          break;
        endif
        rows(end+1, :) = v;
        j++;
      endwhile

      if (isempty (rows))
        error ("parse_nfd_file: empty data block at line %d", i);
      endif

      if (isempty (x_coords))
        x_coords = x_blk;
        y_coords = rows(:, 1).';
      endif
      blocks_data{end+1} = rows(:, 2:end);
      blocks_roll(end+1) = roll_now;
      i = j - 1;                                      # 블록 끝으로 이동
    endif

    i++;
  endwhile

  ## ----------------------------------------------------------------------
  ## [진폭, 위상] 쌍으로 묶어 3차원 배열로 정리
  ## ----------------------------------------------------------------------
  n_block = numel (blocks_data);
  if (n_block == 0 || mod (n_block, 2) != 0)
    error ("parse_nfd_file: amplitude/phase blocks must come in pairs (found %d)", n_block);
  endif

  n_step = n_block / 2;
  [Ny, Nx] = size (blocks_data{1});
  amplitude_data  = zeros (Ny, Nx, n_step);
  phase_data      = zeros (Ny, Nx, n_step);
  header.roll_deg = zeros (1, n_step);

  for s = 1:n_step
    amp = blocks_data{2*s - 1};
    ph  = blocks_data{2*s};

    ## 위상 블록은 -180 ~ 180 deg 범위여야 하고, 두 블록의 Roll 이 같아야 한다
    if (blocks_roll(2*s - 1) != blocks_roll(2*s) || max (abs (ph(:))) > 180 + 1e-6)
      error ("parse_nfd_file: block order is not [amplitude, phase] at step %d", s);
    endif

    amplitude_data(:, :, s) = amp;
    phase_data(:, :, s)     = ph;
    header.roll_deg(s)      = blocks_roll(2*s - 1);
  endfor

endfunction


## ------------------------------------------------------------------------
## 보조 함수: 문자열 key 바로 뒤의 첫 번째 숫자를 읽는다 (없으면 NaN)
## ------------------------------------------------------------------------
function val = get_after (line, key)
  val = NaN;
  k = strfind (line, key);
  if (! isempty (k))
    tmp = sscanf (line(k(1) + numel (key):end), "%f", 1);
    if (! isempty (tmp))
      val = tmp;
    endif
  endif
endfunction
