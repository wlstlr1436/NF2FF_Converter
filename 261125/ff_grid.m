## ========================================================================
##  ff_grid.m
##  원거리장 좌표계 선택 -> 격자 축, 방향(u, v, theta, phi), 그림용 축(단위 변환)
##
##  ffg = ff_grid (coord_system, angle_unit, axis1, axis2)
##
##  입력:
##    coord_system - "kx-ky", "Azimuth-Elevation", "Alpha-Beta", "Theta-Phi"
##    angle_unit   - 그림 축 단위 "deg", "rad", "/k0"  ("/k0" 은 kx-ky 에서만 가능)
##    axis1, axis2 - (선택) 격자 축 [deg] (nf2ff_setup 의 DFT 범위).  생략하거나 [] 이면 좌표계별 기본 격자
##                   (아래 좌표계 정의).  get_pattern_cuts 가 가운데 점을 0 으로 가정하므로 0 을 가운데로 하는
##                   대칭 격자(홀수 점)여야 하고, Theta-Phi 는 axis2 의 끝값이 +90 이어야 한다
##
##  출력 (구조체. 행렬은 모두 Naxis2 x Naxis1, 행 = axis2, 열 = axis1):
##    ffg.axis1, ffg.axis2    격자 축 [deg] (행벡터). axis1, axis2 를 주지 않으면 좌표계마다 고정된 기본 격자
##    ffg.u, ffg.v            방향 코사인 u = sin(theta) cos(phi), v = sin(theta) sin(phi)
##                            (kx = k*u, ky = k*v).  전방 반구 밖(가시영역 밖)은 NaN
##    ffg.theta, ffg.phi      천정각 [deg] (0 이상), 방위각 [deg] (atan2 (v, u)).  가시영역 밖은 NaN
##    ffg.disp1, ffg.disp2    그림에 쓰는 축 값 (angle_unit 적용)
##    ffg.label1, ffg.label2  그림 축 이름
##    ffg.h_from_row          get_pattern_cuts 의 5번째 인자 (Theta-Phi 만 true)
##
##  좌표계 정의.  방향 r = (u, v, w) = (sin(theta) cos(phi), sin(theta) sin(phi), cos(theta)),
##  x = 수평(스캔 X), y = 수직(스캔 Y), z = 보어사이트.  아래 격자 범위는 기본값이다 (axis1, axis2 로 바꿀 수 있다)
##    kx-ky              격자 = 등가 각도 (a, b), -89:1:89 x -89:1:89
##                         u = sin(a),  v = sin(b)         (kx/k0 = sin(a), ky/k0 = sin(b))
##    Azimuth-Elevation  격자 = (A, E),   -89:1:89 x -89:1:89
##                         u = cos(E) sin(A),  v = sin(E),  w = cos(E) cos(A)
##    Alpha-Beta         격자 = (alpha, beta), -89:1:89 x -89:1:89
##                         u = sin(alpha),  v = cos(alpha) sin(beta),  w = cos(alpha) cos(beta)
##    Theta-Phi          격자 = (theta, phi), theta -180:1:180 x phi -90:1:90
##                         theta < 0 은 phi + 180 deg 와 같은 방향.  |theta| >= 90 은 전방 반구 밖이라 NaN
##  Azimuth-Elevation, Alpha-Beta 는 Ludwig 2 정의의 두 가지 각도 체계 (A, E) 와 (alpha, epsilon) 이다.
##  네 좌표계 모두 두 주평면 (phi = 0 : XZ, phi = 90 : YZ) 위에서는 격자 값의 절댓값이 theta 이다.
## ========================================================================
function ffg = ff_grid (coord_system, angle_unit, axis1, axis2)

  if (nargin < 3)
    axis1 = [];                                  # 생략하면 좌표계별 기본 격자
  endif
  if (nargin < 4)
    axis2 = [];
  endif

  ## 각 case 의 기본 축은 merge 로 고른다 (axis1, axis2 가 비어 있으면 기본 축, 아니면 주어진 축)
  switch (coord_system)
    case "kx-ky"
      ffg.axis1 = merge (isempty (axis1), -89:1:89, axis1(:).');   # kx 등가 각도 [deg]
      ffg.axis2 = merge (isempty (axis2), -89:1:89, axis2(:).');   # ky 등가 각도 [deg]
      [A1, A2] = meshgrid (ffg.axis1, ffg.axis2);
      u = sind (A1);
      v = sind (A2);
      w = sqrt (max (1 - u.^2 - v.^2, 0));
      name1 = "kx equiv. angle";
      name2 = "ky equiv. angle";
    case "Azimuth-Elevation"
      ffg.axis1 = merge (isempty (axis1), -89:1:89, axis1(:).');   # Azimuth A [deg]
      ffg.axis2 = merge (isempty (axis2), -89:1:89, axis2(:).');   # Elevation E [deg]
      [A1, A2] = meshgrid (ffg.axis1, ffg.axis2);
      u = cosd (A2) .* sind (A1);
      v = sind (A2);
      w = cosd (A2) .* cosd (A1);
      name1 = "Azimuth";
      name2 = "Elevation";
    case "Alpha-Beta"
      ffg.axis1 = merge (isempty (axis1), -89:1:89, axis1(:).');   # Alpha [deg]
      ffg.axis2 = merge (isempty (axis2), -89:1:89, axis2(:).');   # Beta [deg]
      [A1, A2] = meshgrid (ffg.axis1, ffg.axis2);
      u = sind (A1);
      v = cosd (A1) .* sind (A2);
      w = cosd (A1) .* cosd (A2);
      name1 = "Alpha";
      name2 = "Beta";
    case "Theta-Phi"
      ffg.axis1 = merge (isempty (axis1), -180:1:180, axis1(:).'); # Theta (부호 있음) [deg]
      ffg.axis2 = merge (isempty (axis2), -90:1:90, axis2(:).');   # Phi [deg]
      [A1, A2] = meshgrid (ffg.axis1, ffg.axis2);
      u = sind (A1) .* cosd (A2);
      v = sind (A1) .* sind (A2);
      w = cosd (A1);
      name1 = "Theta";
      name2 = "Phi";
    otherwise
      error ("ff_grid: unknown coord_system '%s' (kx-ky, Azimuth-Elevation, Alpha-Beta, Theta-Phi)", ...
             coord_system);
  endswitch

  ## 가시영역(전방 반구, w > 0).  경계 근처의 부동소수점 흔들림을 피하려고 작은 여유를 둔다
  visible = w > 1e-6;
  u(! visible) = NaN;
  v(! visible) = NaN;

  theta = rad2deg (acos (w));
  theta(! visible) = NaN;
  phi = rad2deg (atan2 (v, u)) + 0;              # 비가시 영역은 NaN.  + 0 은 -0 을 0 으로 바꾼다

  ffg.u     = u;
  ffg.v     = v;
  ffg.theta = theta;
  ffg.phi   = phi;

  ## 그림 축 단위
  switch (angle_unit)
    case "deg"
      ffg.disp1 = ffg.axis1;
      ffg.disp2 = ffg.axis2;
      ffg.label1 = [name1, " [deg]"];
      ffg.label2 = [name2, " [deg]"];
    case "rad"
      ffg.disp1 = deg2rad (ffg.axis1);
      ffg.disp2 = deg2rad (ffg.axis2);
      ffg.label1 = [name1, " [rad]"];
      ffg.label2 = [name2, " [rad]"];
    case "/k0"
      if (! strcmp (coord_system, "kx-ky"))
        error ("ff_grid: angle_unit '/k0' is only available for kx-ky");
      endif
      ffg.disp1 = sind (ffg.axis1);              # kx/k0
      ffg.disp2 = sind (ffg.axis2);              # ky/k0
      ffg.label1 = "kx/k0";
      ffg.label2 = "ky/k0";
    otherwise
      error ("ff_grid: unknown angle_unit '%s' (deg, rad, /k0)", angle_unit);
  endswitch

  ## Theta-Phi 격자는 둘째 주평면 컷(phi = 90)이 마지막 행이다
  ffg.h_from_row = strcmp (coord_system, "Theta-Phi");

endfunction
