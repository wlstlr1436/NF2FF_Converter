## ========================================================================
##  ff_store.m
##  원거리장 결과 레코드를 주파수 오름차순 구조체 배열 ff_results 에 넣는다
##
##  ff_results = ff_store (ff_results, rec)
##
##  입력:
##    ff_results - 지금까지의 결과 구조체 배열 ([] 이면 비어 있음)
##    rec        - 새 레코드 (아래 필드.  모든 레코드의 필드 구성이 같아야 한다)
##
##  출력:
##    ff_results - rec 를 더하고 frequency_hz 오름차순으로 정렬한 구조체 배열.
##                 주파수가 같은 레코드는 넣은 순서(묶음 이름 순서)를 유지하므로
##                 같은 주파수의 측정이 여러 개여도 덮어쓰지 않고 name 으로 구분한다.
##
##  레코드 ff_results(i) 의 필드  (행렬은 모두 Naxis2 x Naxis1, 행 = axis2, 열 = axis1):
##    name, file, variant      측정 묶음 이름, 사용한 파일 이름, 파일 접미사 "P1" / "P2" / ""
##    frequency_hz             측정 주파수 [Hz]
##    frequency_ghz            측정 주파수 [GHz]
##    pol_measured             측정한 프로브 편파 "E//X", "E//Y", "E//X+E//Y"
##    coord_system             좌표계 (kx-ky, Azimuth-Elevation, Alpha-Beta, Theta-Phi)
##    angle_unit               그림 축 단위 (deg, rad, /k0)
##    field_component          전계 성분 선택 (Horizontal-Vertical, Azimuth-Elevation, Alpha-Beta, LHCP-RHCP)
##    axis1, axis2             격자 축 [deg] (행벡터)
##    disp1, disp2             angle_unit 을 적용한 축 값
##    label1, label2           축 이름
##    theta, phi               각 격자점의 천정각(0 이상), 방위각 [deg].  전방 반구 밖은 NaN
##    E_theta, E_phi           원거리장 theta, phi 성분 (복소, 공통 상수 j*k*e^{-jkr}/(2*pi*r) 생략,
##                             프로브 보정 완료).  한 편파만 측정했으면 없는 편파를 0 으로 둔 값
##    comp_names               선택한 성분 이름 {이름1, 이름2}
##    E_comp1, E_comp2         선택한 성분 (복소).  측정하지 않은 쪽은 전부 NaN
##    ref_max                  0 dB 기준 선형 진폭 (표시각 이내 두 성분 중 큰 쪽의 최댓값)
##    e_plane, h_plane         comp1 의 phi = 0, phi = 90 주평면 컷  (get_pattern_cuts 구조체, 없으면 [])
##    e_plane_cx, h_plane_cx   comp2 의 phi = 0, phi = 90 주평면 컷  (없으면 [])
##    max_theta                컷과 ref_max 에 쓴 최대 표시 각도 [deg]
##    valid_angle_deg          스캔 영역에서 구한 유효 각도 [deg]
##    header                   parse_nfd_file 이 읽은 헤더 구조체 (프로브, AUT, Roll 정보 등)
##
##  "Farfield 결과정리 코드" 를 붙일 때는 main_nf2ff.m 의 7번 섹션에서
##  ff_results(i).필드  또는  [ff_results.frequency_hz]  처럼 읽으면 된다.
## ========================================================================
function ff_results = ff_store (ff_results, rec)

  if (isempty (ff_results))
    ff_results = rec;
  else
    ff_results(end+1) = rec;
  endif

  ## 주파수 오름차순 (sort 는 안정 정렬이라 같은 주파수는 넣은 순서를 유지한다)
  [~, order] = sort ([ff_results.frequency_hz]);
  ff_results = ff_results(order);

endfunction
