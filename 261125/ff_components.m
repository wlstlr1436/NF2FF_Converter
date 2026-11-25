## ========================================================================
##  ff_components.m
##  원거리장 (E_theta, E_phi) -> 선택한 전계 성분 2개 (comp1, comp2)
##
##  [E1, E2, names] = ff_components (E_theta, E_phi, u, v, field_component)
##
##  입력:
##    E_theta, E_phi  - 원거리장의 theta, phi 성분 (복소, vector_far_field 출력)
##    u, v            - 같은 점의 방향 코사인 (E_theta 와 같은 크기, 가시영역 밖은 NaN)
##    field_component - "Horizontal-Vertical", "Azimuth-Elevation", "Alpha-Beta", "LHCP-RHCP"
##
##  출력:
##    E1, E2 - 선택한 성분 (E_theta 와 같은 크기, 복소).  E1 = x편파(수평) 쪽, E2 = y편파(수직) 쪽
##    names  - 성분 이름 {이름1, 이름2}
##
##  정의 (방향 r = (u, v, w), w = cos(theta), phi = atan2 (v, u)):
##    Horizontal-Vertical  Ludwig 3.  H = E_theta cos(phi) - E_phi sin(phi),  V = E_theta sin(phi) + E_phi cos(phi)
##    Azimuth-Elevation    Ludwig 2 (A, E) 좌표의 단위벡터에 투영.  u = cos(E) sin(A), v = sin(E)
##                           a_A = (cos A, 0, -sin A),  a_E = (-sin E sin A, cos E, -sin E cos A)
##    Alpha-Beta           Ludwig 2 (alpha, beta) 좌표의 단위벡터에 투영.  u = sin(alpha), v = cos(alpha) sin(beta)
##                           a_alpha = (cos al, -sin al sin be, -sin al cos be),  a_beta = (0, cos be, -sin be)
##    LHCP-RHCP            H, V 로부터 L = (H + jV)/sqrt(2),  R = (H - jV)/sqrt(2)
##                         기준 PNFM FF-DFT 결과(.ffd)의 명명 규약에 맞춘 정의이다.  같은 NF 데이터에서
##                         기준 파일의 LHCP 가 이 식의 L 과 일치함을 확인했다.  시간 규약 e^{+jwt} 에서는
##                         IEEE 회전 방향 명칭과 L/R 이 반대로 보인다 (Ey = -j Ex 인 파가 L 로 나온다)
##  투영은 (E_theta, E_phi) 를 직교 좌표 (Ex, Ey, Ez) 로 바꾼 뒤 단위벡터와의 내적(켤레 없음)으로 구한다.
##  단위벡터는 격자 각도에 대한 r 의 편미분 (좌표 단위벡터) 에서 직접 유도한 것이다.
## ========================================================================
function [E1, E2, names] = ff_components (E_theta, E_phi, u, v, field_component)

  sin_t = sqrt (u.^2 + v.^2);
  cos_t = sqrt (max (1 - sin_t.^2, 0));          # w
  phi   = atan2 (v, u);

  ## Ludwig 3 (Horizontal, Vertical)
  H = E_theta .* cos (phi) - E_phi .* sin (phi);
  V = E_theta .* sin (phi) + E_phi .* cos (phi);

  ## 직교 좌표 성분
  Ex = E_theta .* cos_t .* cos (phi) - E_phi .* sin (phi);
  Ey = E_theta .* cos_t .* sin (phi) + E_phi .* cos (phi);
  Ez = -E_theta .* sin_t;

  switch (field_component)
    case "Horizontal-Vertical"
      E1 = H;
      E2 = V;
      names = {"Horizontal", "Vertical"};
    case "Azimuth-Elevation"
      az = atan2 (u, cos_t);                     # u = cos(E) sin(A),  w = cos(E) cos(A)
      el = asin (v);                             # v = sin(E)
      E1 = Ex .* cos (az) - Ez .* sin (az);
      E2 = -Ex .* sin (el) .* sin (az) + Ey .* cos (el) - Ez .* sin (el) .* cos (az);
      names = {"Azimuth", "Elevation"};
    case "Alpha-Beta"
      al = asin (u);                             # u = sin(alpha)
      be = atan2 (v, cos_t);                     # v = cos(alpha) sin(beta),  w = cos(alpha) cos(beta)
      E1 = Ex .* cos (al) - Ey .* sin (al) .* sin (be) - Ez .* sin (al) .* cos (be);
      E2 = Ey .* cos (be) - Ez .* sin (be);
      names = {"Alpha", "Beta"};
    case "LHCP-RHCP"
      E1 = (H + 1j * V) / sqrt (2);
      E2 = (H - 1j * V) / sqrt (2);
      names = {"LHCP", "RHCP"};
    otherwise
      error ("ff_components: unknown field_component '%s' (Horizontal-Vertical, Azimuth-Elevation, Alpha-Beta, LHCP-RHCP)", ...
             field_component);
  endswitch

endfunction
