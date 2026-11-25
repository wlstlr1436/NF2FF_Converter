## ========================================================================
##  get_pattern_cuts.m
##  주평면 컷 추출 (부호 있는 theta, 가시영역만) 과 -3 dB 빔폭 계산
##
##  [e_plane, h_plane] = get_pattern_cuts (E_ff, theta, max_theta, ref_max, h_from_row)
##
##  입력:
##    E_ff      - 복소 전계 행렬 (행 = ky, 열 = kx, 비가시 영역 = NaN)
##                (공편파 E_co 또는 교차편파 E_cross 를 넣는다)
##    theta     - 천정각 행렬 [deg], 0 이상 (nf2ff_transform 출력, 비가시 = NaN)
##    max_theta - 최대 theta 각도 [deg]
##    ref_max   - (선택) 0 dB 기준이 되는 선형 진폭.
##                생략하면 각 컷의 최대값으로 정규화한다.
##                교차편파를 공편파 피크 기준으로 보려면 공편파 최대값을 넣는다.
##    h_from_row - (선택) true 이면 둘째 컷(h_plane)을 마지막 행(phi = +90 deg)에서 추출한다.
##                 Theta-Phi 격자(열 = 부호 있는 theta, 행 = phi)용. 생략하면 false
##
##  출력 (구조체, 모든 벡터는 열벡터):
##    e_plane - phi =  0 deg 컷 (XZ 평면, ky = 0 인 행).  E//X 주편파(HP)면 E-plane
##    h_plane - phi = 90 deg 컷 (YZ 평면, kx = 0 인 열).  HP 이면 H-plane
##      .theta       부호 있는 theta [deg] (오름차순).  phi=0 컷은 +kx 쪽이 +,
##                   phi=90 컷은 +ky 쪽이 +
##      .pattern_db  패턴 [dB]
##      .peak_theta  컷의 최대값 위치 [deg]
##      .hpbw        -3 dB 빔폭 [deg] (피크에서 바깥쪽으로 처음 -3 dB 아래로 내려가는
##                   두 지점을 선형 보간, 찾지 못하면 NaN)
## ========================================================================
function [e_plane, h_plane] = get_pattern_cuts (E_ff, theta, max_theta, ref_max, h_from_row)

  if (nargin < 4)
    ref_max = [];                 # 컷 자체의 최대값으로 정규화
  endif
  if (nargin < 5)
    h_from_row = false;           # 둘째 컷은 kx = 0 인 열
  endif

  [Ny, Nx] = size (E_ff);

  ## kx = 0, ky = 0 에 해당하는 중심 인덱스 (nf2ff_transform 의 fftshift 순서와 동일)
  center_x = floor (Nx / 2) + 1;
  center_y = floor (Ny / 2) + 1;

  ## ----------------------------------------------------------------------
  ## phi = 0 deg 컷 (XZ 평면): ky = 0 인 행.  theta 부호 = kx 부호
  ## ----------------------------------------------------------------------
  e_field = E_ff(center_y, :).';
  e_theta = theta(center_y, :).' .* sign ((1:Nx).' - center_x);

  ## ----------------------------------------------------------------------
  ## phi = 90 deg 컷 (YZ 평면): kx = 0 인 열.  theta 부호 = ky 부호
  ## ----------------------------------------------------------------------
  if (h_from_row)
    ## Theta-Phi 격자: 둘째 컷은 마지막 행(phi = +90 deg)을 따라 부호 있는 theta 로 그린다
    h_field = E_ff(Ny, :).';
    h_theta = theta(Ny, :).' .* sign ((1:Nx).' - center_x);
  else
    h_field = E_ff(:, center_x);
    h_theta = theta(:, center_x) .* sign ((1:Ny).' - center_y);
  endif

  e_plane = make_cut (e_field, e_theta, max_theta, ref_max);
  h_plane = make_cut (h_field, h_theta, max_theta, ref_max);

endfunction


## ------------------------------------------------------------------------
## 보조 함수: 한 개의 컷 구조체 만들기
## ------------------------------------------------------------------------
function cut = make_cut (field, th, max_theta, ref_max)

  ## 가시영역(NaN 아님)이면서 |theta| <= max_theta 인 점만 사용
  valid = ! isnan (th) & ! isnan (field) & (abs (th) <= max_theta);
  th    = th(valid);
  amp   = abs (field(valid));

  ## 정규화 기준
  if (isempty (ref_max))
    ref = max (amp);
  else
    ref = ref_max;
  endif

  pattern_db = 20 * log10 (amp / ref + eps);

  ## theta 오름차순 정렬
  [th, order] = sort (th);
  pattern_db  = pattern_db(order);

  cut.theta      = th;
  cut.pattern_db = pattern_db;

  ## 피크 위치와 -3 dB 빔폭
  [pk, ipk] = max (pattern_db);
  cut.peak_theta = th(ipk);
  cut.hpbw       = NaN;

  level = pk - 3;

  ## 왼쪽: 피크에서 theta 가 작아지는 방향으로 처음 level 아래가 되는 지점
  il = ipk;
  while (il > 1 && pattern_db(il) >= level)
    il--;
  endwhile

  ## 오른쪽: 피크에서 theta 가 커지는 방향으로 처음 level 아래가 되는 지점
  ir = ipk;
  while (ir < numel (th) && pattern_db(ir) >= level)
    ir++;
  endwhile

  if (pattern_db(il) < level && pattern_db(ir) < level)
    ## 두 교차 구간 안에서 선형 보간
    th_left  = th(il) + (level - pattern_db(il)) * (th(il+1) - th(il)) ...
               / (pattern_db(il+1) - pattern_db(il));
    th_right = th(ir-1) + (level - pattern_db(ir-1)) * (th(ir) - th(ir-1)) ...
               / (pattern_db(ir) - pattern_db(ir-1));
    cut.hpbw = th_right - th_left;
  endif

endfunction
