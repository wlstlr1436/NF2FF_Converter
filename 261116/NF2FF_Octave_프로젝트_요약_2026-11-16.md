# NF2FF(평면 근접장 → 원거리장) Octave 프로젝트 요약 (갱신본)

| 항목 | 내용 |
|---|---|
| 작성일 | 2026-11-16 (이전 요약 2026-11-06을 갱신) |
| 프로젝트 | 근접장-원거리장 변환 코드 |
| 목표 | PNFM-NFD 평면 근접장 측정 파일(`.nfp`)을 GNU Octave 11.3.0에서 원거리장으로 변환. 1차: 공편파/교차편파 패턴. 2차: 폴더 일괄 변환, 좌표계·단위·전계 성분 선택, 근접장/원거리장 그림 분리, 주파수별 결과 구조체 |
| 상태 | 1차·2차 구현·검증 완료 (샌드박스 Octave 8.4.0). **11.3.0 실행과 실측 `.nfp` 재검증은 아직 안 됨** |
| 사용하는 파일 (13개) | `main_nf2ff.m`, `select_nfp_files.m`, `parse_nfd_file.m`, `nf2ff_dft.m`, `nf2ff_transform.m`(검증용), `vector_far_field.m`, `ff_grid.m`, `ff_components.m`, `ff_store.m`, `get_pattern_cuts.m`, `plot_nearfield.m`, `plot_farfield.m`, `test_nf2ff.m` |
| 폐기 | `plot_results.m` (근접장·원거리장 분리로 쓰이지 않음. 삭제는 사용자가 직접) |

---

## 0. 한눈에 보기

### 지금 해야 할 일 (사용자)

1. Octave 11.3.0에서 `test_nf2ff` 실행 → `All tests passed.` 확인 (실패하면 `FAIL` 줄을 전달). `Temp_01_01_P1.nfp`, `Temp_01_01_P2.nfp`가 같은 폴더에 있으면 T1(파서)도 실행됩니다.
2. 실측 샘플 폴더로 `main_nf2ff` 실행 (`data_folder`만 지정하고 나머지는 기본값: kx-ky, deg, Horizontal-Vertical). 확인할 것:
   - HPBW가 이전 결과(φ=0° 6.70°, φ=90° 6.96°)와 0.3° 이내인지
   - 근접장 그림과 원거리장 그림이 따로 열리는지, PNG 저장(`<이름>_NF.png`, `<이름>_FF.png`), `ff_results` 내용
3. 좌표계·단위·성분을 바꿔 가며 한 번씩 실행 (특히 qt 툴킷에서 그림 모양)
4. Roll ↔ 편파 대응 확인 (기본값: 헤더의 H-pol Roll 0° = E//X). 반대면 `hpol_roll_override_deg = 90`
5. PNFM 매뉴얼의 좌표계·성분 정의와 이 코드의 정의를 대조 (10장 참고)
6. "Farfield 결과정리 코드"를 전달 → `main_nf2ff.m` 7번 섹션에 병합
7. `plot_results.m` 삭제

### 핵심 주의

- 이 샘플에서 교차편파가 공편파와 같게(+0.1 dB) 나오는 것은 버그가 아니라 데이터 특성입니다 (두 편파 크기가 거의 같고 위상차 약 −91°). LHCP-RHCP를 고르면 한쪽만 크게 나오고, 어느 쪽인지는 Roll 대응과 위상 규약에 달려 있습니다.
- 위상 규약(VNA 관례, 시간 규약 e^{+jωt})은 데이터로 확인할 수 없는 가정입니다. 틀리면 패턴이 좌우 반전되고 LHCP/RHCP 좌우가 뒤바뀝니다.
- 근접장 가장자리 절단 레벨이 최대 −21.3 dB라서 −30 dB 아래 부엽은 신뢰하기 어렵습니다. 유효각(약 ±59.2°) 밖은 참고용입니다 (DFT 격자는 ±89°까지 계산하지만 표시는 `max_theta = 60`으로 제한).
- 0 dB 기준이 "표시각 이내 두 성분 중 큰 쪽의 최댓값"으로 바뀌었습니다 (이전: 공편파 최댓값).
- P1만 있는 파일은 프로브 편파가 하나뿐이라 그 성분만 표시됩니다. 교차편파와 LHCP/RHCP는 만들 수 없습니다.

---

## 1. 논의 요약 (시간순)

### 1.1 단계별 진행

| 단계 | 내용 | 결과 |
|---|---|---|
| 1. 1차 요청 | 컨텍스트의 마크다운 5개를 분석해 Octave 11.3.0용 NF2FF 코드 계획 작성. 플랜 모드(승인 전 코드 금지) | 분석·질문을 먼저 진행 |
| 2. 1차 분석 | 파일 역할 정리, 평면 전용 제안, 기존 코드 점검 6건, 충실도 A/B/C 제시 | 사용자 선택: **B + C**, 문제 1~4번 **수정 반영** |
| 3. 1차 확정 계획 | 알고리즘, 파일별 작업, 검증 T1~T6, 가정, 필요 입력 제시 | 사용자 **승인**, 측정 `.nfp` 파일 참조 지시 |
| 4. 1차 구현 | `.nfp` 실제 구조 분석, 7개 파일 구현, Octave 8.4.0 검증 | 결과 보고 완료 |
| 5. 1차 요약 | 논의·작업·할 일 정리 (2026-11-06) | 이전 문서 |
| 6. 2차 요청 (2026-11-11) | 근접장/원거리장 따로 그리기, `NF2FF의 설정 변수`(좌표계·DFT 크기와 범위·단위·전계 성분)로 선택, 선택한 폴더의 `.nfp` 전부 변환 (P1만 있으면 P1, 둘 다 있으면 P2), 선택대로 플롯 | 분석·질문을 먼저 진행 |
| 7. 2차 분석·질문 | 코드 4곳 분석 (한 Figure에 NF·FF 혼합, 파일 1개 고정과 단일 스텝 오류, FFT 격자의 한계, 성분 변환 없음), 가정 정리, 질문 2개 | 선택 방식 = **스크립트 상단 변수**. Roll 질문은 응답이 같은 문구("스크립트 상단 변수")로 와서 Roll 대응도 상단 변수로 두는 것으로 해석 |
| 8. 정의 확인 | Remcom XFdtd 좌표계 문서로 Ludwig-2 각도 관계 확인 | (α,β), (A,E) 관계식 일치. (E,A) 벡터 변환식은 오류로 보여 기하에서 직접 유도 |
| 9. 2차 계획서 | 상단 변수, 처리 흐름, 파일별 변경, 정의 수식, 검증 기준, 주의, 승인 요청 3건 제시 | 사용자 **"승인"** + 추가 요청: 원거리장 결과를 주파수별 struct에 저장, 나중에 결과정리 코드 병합 |
| 10. 2차 구현·검증 | 신규 7개 (`select_nfp_files`, `nf2ff_dft`, `ff_grid`, `ff_components`, `ff_store`, `plot_nearfield`, `plot_farfield`), 수정 4개 (`main_nf2ff`, `vector_far_field`, `get_pattern_cuts`, `test_nf2ff`) | T1~T11 통과 (샌드박스 8.4.0), 변이 테스트·합성 `.nfp` 종단 실행 완료 |
| 11. 2차 요약 | 논의·작업·할 일 정리 | 본 문서 |

### 1.2 컨텍스트 파일의 역할

| 파일 | 내용 | 작업 |
|---|---|---|
| `measurement_data.md` | PNFM-NFD **평면** 스캔 샘플의 렌더링본 (63행 중 2행만 수록) | 입력 형식 참고 |
| `NF2FF_matlab.md` | 평면 NF2FF 5개 파일 | 1차 이식 기준 |
| `NF2FF_python.md` | 위와 같은 알고리즘의 Python판 | 교차 확인용 |
| `NF2FFConverter.md` | 원통형·구형 NF2FF 클래스 + GUI·보정·보고서 (수천 줄) | 제외 (데이터가 평면 스캔) |
| `Octave_호환용_코드.md` | 원통형 GUI 코드의 Octave 호환 수정 노트 | 참고만 |
| `NF2FF의_설정_변수` | FF 선택 항목: 좌표계(kx-ky, Azimuth-Elevation, Alpha-Beta, Theta-Phi)별 DFT 크기·범위, 단위(deg, rad, /k0), 전계 성분(Horizontal-Vertical, Azimuth-Elevation, Alpha-Beta, LHCP-RHCP) | 2차 선택 항목의 근거 |
| `NF2FF_Octave_프로젝트_요약.md` | 2026-11-06 요약 | 본 문서가 갱신 |
| 1차 코드 7개 | `main_nf2ff.m` 등 | 2차에서 수정·확장 |

### 1.3 사용자가 내린 결정 (누적)

**1차**
- **충실도**: A(스칼라, 보정 없음) / B(프로브·cosθ 보정) / C(직교 편파 2개 벡터 변환) 중 **B + C**
- **기존 코드의 알고리즘 문제 1~4번**: 기존 동작 유지가 아니라 **수정 반영**
- **제외 범위**: 원통형·구형, GUI, 보고서, 불확도, 윈도우, 지향성(Directivity), CSV 내보내기 (요청이 없어 뺌)

**2차**
- **선택 방식**: 폴더·좌표계·단위·성분을 **스크립트 상단 변수**로 지정 (대화상자 `uigetdir`·`listdlg`, GUI 창은 선택하지 않음). GUI는 여전히 제외
- **계획 승인**: 정의 대응(Azimuth-Elevation ↔ (A,E), Alpha-Beta ↔ (α,β), kx-ky 범위 = 등가 각도, `/k0`은 kx-ky만), Roll 대응 기본값(헤더 기준 + 상단 override 변수), 정리 사항(`plot_results.m`·`zero_padding_factor` 제거, PNG는 현재 폴더에 `<이름>_NF.png`, `<이름>_FF.png`)을 제안한 대로 승인
- **추가 요청**: 원거리장 결과를 주파수에 따라 struct 구조에 저장하고, 나중에 "Farfield 결과정리 코드"를 주면 병합해서 결과를 정리·출력할 수 있게 코드를 작성

### 1.4 2차에서 오간 주요 논점

| 논점 | 검토한 안 | 결정과 이유 |
|---|---|---|
| 선택 UI | 대화상자 / 스크립트 상단 변수 / GUI 창 | **상단 변수** (사용자 선택. 대화상자가 코드가 가장 짧다고 권장했으나 사용자가 변수 방식을 택함) |
| 좌표계별 격자 계산 | 기존 FFT 결과를 interp2로 재표본 / 선택 격자점에서 직접 DFT | **직접 DFT**. FFT 격자는 약 50° 이상에서 1° 간격이 안 나오고, interp2는 가시영역 가장자리에서 NaN이 번진다. DFT는 격자 제약이 없고 제로패딩이 필요 없다 |
| P1(편파 1개) 변환 | 없는 편파를 0으로 / 다른 가정 | **없는 편파의 스펙트럼을 0**으로 두고 측정한 편파 쪽 성분만 표시. 주평면에서는 한 프로브 편파만으로 해당 성분이 정확하다 (4장 참고) |
| 좌표계·성분 정의 | 벤더 매뉴얼 / 표준 정의 | 매뉴얼이 없어 **표준(Ludwig) 정의**를 쓰고 XFdtd 문서와 기하 유도로 대조. PNFM 매뉴얼 대조는 사용자에게 요청 (10장) |
| Roll 90° 스텝의 편파 | E//X / E//Y / 모름 | 답이 확정되지 않아 **기본 = 헤더 기준 + 상단 override 변수** |
| 결과 저장 구조 | 주파수를 키로 한 필드명 / 주파수 오름차순 구조체 배열 | **구조체 배열**. 필드명에 숫자를 쓸 수 없고, 반복·정렬·필터가 쉽다 (제 가정이며 결과정리 코드의 형식에 따라 조정 가능) |
| 파일 하나가 잘못됐을 때 | 전체 중단 / 건너뜀 | **건너뛰고** `ERROR` 줄 출력 후 계속, 마지막에 오류 수 출력 |

---

## 2. 작업 원칙 (계속 유지할 것)

- 플랜 모드: 코드베이스 분석 → 마크다운 계획 → **승인 후에만 코드 작성**. 상세 답변 전에 추가·수정할 점을 먼저 확인. 2차에서도 "분석·질문 → 계획서 → 승인 → 구현" 순서로 진행
- 가정은 명시하고, 불확실하거나 해석이 여럿이면 임의로 고르지 않고 질문. 더 단순한 방법이 있으면 말하고 필요하면 반박
- 최소 코드: 요청 밖 기능·추상화·설정 옵션 금지. 기존 코드는 필요한 부분만 수정하고 **변수·스타일을 임의로 바꾸지 않음** (기존 변수명 `E_nf`, `E_nf_y`, `E_ff`, `e_plane`, `h_plane`, `e_plane_cx`, `h_plane_cx`, `max_theta`, `dynamic_range` 등 유지)
- Octave 고유 문법 사용 (`endif`, `!`, `!=`, `++`, `printf`, `end_try_catch` 등), 주석은 한글로 자세하게, Command Window 출력은 영어로 간결하게
- 목표 기반 실행: 검증 기준을 먼저 정하고 통과할 때까지 반복
- 참고 자료: Octave 공식 문서(docs.octave.org, octave.sourceforge.io), instrument-control 패키지 문서, Keysight N52xxB 및 Copper Mountain Tech 도움말

---

## 3. 입력 데이터(`.nfp`) 분석

### 3.1 파일 형식

- 텍스트 파일, 줄 끝 CRLF, 한글은 **CP949**
- 헤더는 `NFM Setup End` 줄에서 끝남
- 그 뒤로 Roll 스텝마다 **[진폭 블록, 위상 블록]** 쌍이 이어짐
- 블록 구성: `Para … Roll = 값` 줄, `Power[dB] Emax=…` 줄, `X[cm]-Y[cm] x1 … x63` 줄, Y 행 63개 (각 행의 첫 열이 Y 좌표, 이어서 값 63개). 행 = Y, 열 = X

### 3.2 두 파일의 관계

| 파일 | 크기 | 스텝 |
|---|---|---|
| `Temp_01_01_P2.nfp` | 527줄 / 348 KB | Step 1: Roll 90°, Step 2: Roll 0° |
| `Temp_01_01_P1.nfp` | 383줄 / 179 KB | Roll 90° 한 개. **P2의 Roll 90° 스텝과 진폭·위상 배열이 완전히 동일** |

→ 같은 측정의 P1/P2가 둘 다 있으면 P2 하나로 충분합니다 (2차 폴더 처리 규칙의 근거). 이번 2차 작업의 샌드박스에는 실측 `.nfp`가 없어서 합성 `.nfp`로 검증했습니다.

### 3.3 헤더 주요 값 (P2)

| 항목 | 값 |
|---|---|
| 주파수 | 22 GHz (λ = 13.63 mm) |
| 프로브 | OEWG-WR34-N, 폭 4.318 mm × 높이 8.636 mm, `H-pol Roll Angle = 0°` |
| 프로브–AUT 거리 | 6 cm (4.4λ) |
| AUT | 96 × 96 mm (7.0λ), 주편파 HP, 중심 (0, 0) cm. 설명 줄: "X-밴드 표준혼 수평설치(E-plane 기준)" |
| 스캔 | X, Y 각각 −14.88 ~ +14.88 cm, 스텝 0.48 cm (0.352λ, λ/2 이내), 63 × 63 |
| Roll 축 | Start 90, Step 0, No. 2 (실제 위치는 90°, 0°). `Cross Pol. NF Data Include = 1` |
| 유효각 | θ = atan((L−D)/2d) ≈ **59.2°** (L = 29.76 cm, D = 9.6 cm, d = 6 cm) |

### 3.4 측정값 관찰

- 진폭 피크: Roll 90° **−20.12 dB**, Roll 0° **−21.54 dB**. 둘 다 (X, Y) = (1.92, 1.92) cm이고 두 진폭 맵의 상관은 0.958
- 근접장 진폭이 **4-로브 구조**(오버모드 혼 특성으로 보임)라서 최대 로브가 (1.92, 1.92)에 있는 것으로 보는 편이 맞음. 1차 분석에서 "AUT가 스캔 중심에서 어긋남"이라고 한 것은 **정정**: 헤더상 AUT 중심은 (0, 0)
- 노이즈 바닥: 피크 대비 하위 10 % 분위수가 약 −40 ~ −42 dB, 하위 1 %가 약 −49 ~ −54 dB → **동적 범위 약 40 dB 안팎**
- 가장자리 절단 레벨(피크 대비): E//X(Roll 0°) 최대 −21.3 dB / 평균 −34.9 dB, E//Y(Roll 90°) 최대 −24.6 dB / 평균 −37.4 dB
- 보어사이트에서 |E//Y| / |E//X| = +0.06 dB, 위상차 약 −90.7° → 원편파에 가까운 관계
- `measurement_data.md`는 원본을 단순화한 렌더링본: Step-2가 "Step −90, No. 1"로 적혀 있으나 원본은 "Step 0, No. 2"이고, 63행 중 2행만 수록. 파서는 원본 기준으로 설계

---

## 4. 알고리즘 (구현 기준)

**좌표·규약**: 행 = Y, 열 = X. AUT 개구면 z = 0, 스캔면 z = d. 시간 규약 e^{+jωt}(위상이 거리에 따라 감소, VNA 관례), 푸리에 커널 e^{+j(kx·x + ky·y)}. 진폭 dB = 20·log10|E|. 방향 r̂ = (u, v, w) = (sinθcosφ, sinθsinφ, cosθ), (kx, ky) = k·(u, v)

1. **복소장**: `E = 10^(dB/20) · e^{j·deg}`. 프로브 E//X = 헤더의 H-pol Roll 각도 스텝(또는 `hpol_roll_override_deg`), E//Y = 나머지 스텝. Roll 스텝이 하나(P1)면 그 편파 하나만 있다
2. **스펙트럼 (직접 DFT)**: `W(kx,ky) = dx·dy·Σ E(x,y)·e^{+j(kx·x + ky·y)}`. 좌표는 스캔 중심 샘플(인덱스 ⌊N/2⌋+1)이 원점. 선택한 격자점에서만 계산한다 (`nf2ff_dft`). `nf2ff_transform`(제로패딩 FFT)과 같은 규약이라 같은 점에서 같은 값이다 (상대오차 1e-15 수준). 제로패딩이 필요 없다
3. **거리 보정**: `U = W · e^{+j·kz·d}`, `kz = √(k² − kx² − ky²)` (가시영역 kz² > 0만, 밖은 NaN)
4. **프로브 보정**: `P1 = U1/G1`, `P2 = U2/G2`. G는 TE10 개구 전계 모델(무한 플랜지 가정)
   - `G1 = b·sinc(kx·b/2) · (2a/π)·cos(ky·a/2)/(1 − (ky·a/π)²)`, `G2 = G1(ky, kx)`
   - a = 8.636 mm(넓은 변), b = 4.318 mm(좁은 변, E 방향), sinc(u) = sin(u)/u, 분모가 0이 되는 점은 극한값 π/4
   - 한 편파만 측정했으면 없는 편파의 스펙트럼을 0으로 둔다 (가시영역 밖의 NaN은 유지)
5. **벡터 원거리장**: `Eθ = cosθ·(P1·cosφ + P2·sinφ)/k`, `Eφ = (−P1·sinφ + P2·cosφ)/k`
6. **좌표계 선택** (`ff_grid`): 격자는 좌표계마다 고정이다

| 좌표계 | 격자 (axis1 × axis2) | 방향 |
|---|---|---|
| kx-ky | 등가 각도 (a, b): −89:1:89 × −89:1:89 | u = sin a, v = sin b (kx/k0 = sin a). u²+v²≥1인 모서리는 NaN |
| Azimuth-Elevation | (A, E): −89:1:89 × −89:1:89 | u = cosE·sinA, v = sinE, w = cosE·cosA |
| Alpha-Beta | (α, β): −89:1:89 × −89:1:89 | u = sinα, v = cosα·sinβ, w = cosα·cosβ |
| Theta-Phi | θ −180:1:180 × φ −90:1:90 | u = sinθcosφ, v = sinθsinφ, w = cosθ (θ<0은 φ+180°와 같은 방향). w≤0은 NaN (평면 스캔은 전방 반구만) |

   네 좌표계 모두 두 주평면(φ=0: XZ, φ=90: YZ) 위에서는 θ = 격자 값의 절댓값이다. Azimuth-Elevation과 Alpha-Beta는 Ludwig-2의 두 각도 체계 (E,A)와 (α,ε)에 대응시킨 것이다. 단위는 그림 축 표시용이다 (deg, rad, `/k0` = kx-ky에서만 kx/k0, ky/k0)

7. **전계 성분 선택** (`ff_components`): comp1 = x편파(수평) 쪽, comp2 = y편파(수직) 쪽

| 성분 (comp1, comp2) | 정의 |
|---|---|
| Horizontal-Vertical | Ludwig-3: H = Eθ·cosφ − Eφ·sinφ, V = Eθ·sinφ + Eφ·cosφ (1차의 공편파/교차편파와 같은 식) |
| Azimuth-Elevation | Ludwig-2 (A,E): (Eθ, Eφ)를 직교 성분 (Ex, Ey, Ez)로 바꾼 뒤 â_A = (cosA, 0, −sinA), â_E = (−sinE·sinA, cosE, −sinE·cosA)에 투영 |
| Alpha-Beta | Ludwig-2 (α,β): â_α = (cosα, −sinα·sinβ, −sinα·cosβ), â_β = (0, cosβ, −sinβ)에 투영 |
| LHCP-RHCP | L = (H − jV)/√2, R = (H + jV)/√2 (IEEE 회전 방향, e^{+jωt} 가정) |

   단위벡터는 ∂r̂/∂각(좌표 단위벡터)에서 직접 유도했다. Remcom XFdtd 문서의 각도 관계식은 위 격자 정의와 일치하지만, 같은 문서의 (E,A) 벡터 변환식은 â_E가 r̂과 수직이 아니어서(y 성분 부호 오류로 보임) 쓰지 않았다.

8. **단일 편파(P1) 처리**: E//X만 있으면 comp1만, E//Y만 있으면 comp2만 유효하고 나머지는 NaN이다. LHCP-RHCP는 두 편파가 필요해서 해당 파일은 `ERROR` 줄을 내고 건너뛴다.
   - 주평면에서는 한 편파만으로 정확하다: φ=0에서 공편파 = cosθ·P1/k, 교차편파 = P2/k. φ=90에서 공편파 = P1/k, 교차편파 = cosθ·P2/k
   - 주평면 밖에서는 없는 편파의 기여(공편파에서 ∝ (cosθ−1)·sinφ·cosφ·P2)가 빠진다
9. **정규화와 컷**: 0 dB = 표시각(`max_theta`) 이내 두 성분 중 큰 쪽의 최댓값. 컷은 φ=0(XZ, `e_plane`)과 φ=90(YZ, `h_plane`) 두 주평면 (Theta-Phi는 마지막 행이 φ=90). θ는 부호 포함. HPBW는 피크에서 바깥쪽으로 처음 −3 dB 아래가 되는 두 지점을 선형 보간
10. **저장**: 묶음마다 레코드를 만들어 `ff_results`(주파수 오름차순 구조체 배열)에 넣는다 (5.3절)

**유도 메모**: 상반정리 결합식 `U1 = (G1/kz)[(k²−ky²)Tx + kx·ky·Ty]`, `U2 = (G2/kz)[kx·ky·Tx + (k²−kx²)Ty]`를 2×2로 풀면 위 5번의 회전 형태로 정리됩니다 (행렬식 = G1·G2·k², 가시영역에서 0이 아님, 1/kz 특이성 없음). 1차 T4에서 텐서 경로와 원거리장 기저(θ̂/φ̂) 내적 경로, 두 가지로 확인했습니다.

---

## 5. 구현 결과물

### 5.1 파일 구성

| 파일 | 상태 | 시그니처 / 역할 |
|---|---|---|
| `main_nf2ff.m` | 수정 (구조 변경) | 스크립트. 상단 변수, 폴더 스캔, 묶음별 루프(파싱 → 복소장 → DFT → 성분 → 컷 → 저장 → 그림 → 요약), 7번 섹션(결과 정리 자리) |
| `select_nfp_files.m` | 신규 | `sel = select_nfp_files (folder)`. 폴더의 `.nfp`를 `_P1`/`_P2`를 뗀 이름으로 묶고 P2 > P1 > 접미사 없음 순으로 한 파일 선택. 하위 폴더 제외, `regexp` 미사용 |
| `parse_nfd_file.m` | 유지 | `[header, x_coords, y_coords, amplitude_data, phase_data] = parse_nfd_file (filename)` |
| `nf2ff_dft.m` | 신규 | `U = nf2ff_dft (E_nf, x, y, z0, frequency, KX, KY)`. 임의 (kx,ky) 점에서 직접 DFT + 거리 보정, 가시영역 밖 NaN |
| `nf2ff_transform.m` | 유지 (메인에서는 미사용) | 제로패딩 FFT. 테스트에서 DFT 검증 기준으로 사용 |
| `vector_far_field.m` | 수정 (소폭) | `kx, ky`가 `E_ff`와 같은 크기 행렬이면 meshgrid 생략 (기존 호출은 그대로 동작) |
| `ff_grid.m` | 신규 | `ffg = ff_grid (coord_system, angle_unit)`. 격자 축, 방향 코사인 u·v, θ·φ, 그림 축(단위 적용), 라벨, `h_from_row` |
| `ff_components.m` | 신규 | `[E1, E2, names] = ff_components (E_theta, E_phi, u, v, field_component)` |
| `ff_store.m` | 신규 | `ff_results = ff_store (ff_results, rec)`. 주파수 오름차순 정렬(안정 정렬), 필드 설명 포함 |
| `get_pattern_cuts.m` | 수정 (소폭) | 5번째 선택 인자 `h_from_row` 추가 (Theta-Phi: 둘째 컷을 φ=90 행에서 추출). 기존 호출은 그대로 동작 |
| `plot_nearfield.m` | 신규 | `plot_nearfield (E_nf, E_nf_y, x_m, y_m, name, dynamic_range, png_file)` |
| `plot_farfield.m` | 신규 | `plot_farfield (rec, max_theta, dynamic_range, png_file)` |
| `plot_results.m` | 폐기 | 근접장·원거리장 분리로 쓰이지 않음 |
| `test_nf2ff.m` | 수정 | T1~T6 유지, T7~T11 추가 |

### 5.2 상단 변수와 실행 흐름

| 변수 | 값 |
|---|---|
| `data_folder` | `.nfp` 폴더 경로 (기존 `filename` 대체, 하위 폴더는 보지 않음) |
| `coord_system` | `"kx-ky"`, `"Azimuth-Elevation"`, `"Alpha-Beta"`, `"Theta-Phi"` |
| `angle_unit` | `"deg"`, `"rad"`, `"/k0"` (그림 축 단위, `/k0`은 kx-ky만) |
| `field_component` | `"Horizontal-Vertical"`, `"Azimuth-Elevation"`, `"Alpha-Beta"`, `"LHCP-RHCP"` |
| `hpol_roll_override_deg` | `NaN`이면 헤더의 H-pol Roll 사용, 숫자면 그 Roll 각도에서 프로브 E//X |

`max_theta = 60`, `dynamic_range = 40`은 기존 자리(루프 안 4·5번 섹션)에 그대로 있습니다. `zero_padding_factor`는 제거했습니다 (DFT에는 불필요).

**흐름**: 선택값 검사(잘못되면 즉시 오류) → `select_nfp_files` → 묶음마다 [파싱 → Roll 대응으로 E//X, E//Y 배정 → 복소장 → 직접 DFT → 프로브 보정 → 성분 변환 → 컷 → `ff_results`에 저장 → 근접장 Figure와 원거리장 Figure → 요약 출력]. 한 묶음에서 오류가 나면 `ERROR` 줄을 출력하고 다음 묶음으로 넘어갑니다.

### 5.3 주파수별 결과 구조체 `ff_results`

주파수 오름차순 구조체 배열입니다. 같은 주파수의 측정이 여러 개여도 덮어쓰지 않고 넣은 순서(묶음 이름 순서)를 유지하며 `name`으로 구분합니다. 행렬은 모두 Naxis2 × Naxis1 (행 = axis2, 열 = axis1)입니다.

| 필드 | 내용 |
|---|---|
| `name`, `file`, `variant` | 측정 묶음 이름, 사용한 파일 이름, 접미사 `"P1"`/`"P2"`/`""` |
| `frequency_hz`, `frequency_ghz` | 측정 주파수 |
| `pol_measured` | 측정한 프로브 편파 `"E//X"`, `"E//Y"`, `"E//X+E//Y"` |
| `coord_system`, `angle_unit`, `field_component` | 변환 때 선택한 값 |
| `axis1`, `axis2` | 격자 축 [deg] (행벡터) |
| `disp1`, `disp2`, `label1`, `label2` | 단위를 적용한 축 값과 축 이름 |
| `theta`, `phi` | 각 격자점의 천정각(0 이상), 방위각 [deg]. 전방 반구 밖은 NaN |
| `E_theta`, `E_phi` | 원거리장 theta, phi 성분 (복소, 공통 상수 생략, 프로브 보정 완료). 한 편파만 측정했으면 없는 편파를 0으로 둔 값 |
| `comp_names`, `E_comp1`, `E_comp2` | 선택한 성분 이름과 값 (복소). 측정하지 않은 쪽은 전부 NaN |
| `ref_max` | 0 dB 기준 선형 진폭 |
| `e_plane`, `h_plane` | comp1의 φ=0, φ=90 주평면 컷 (`theta`, `pattern_db`, `peak_theta`, `hpbw`). 없으면 `[]` |
| `e_plane_cx`, `h_plane_cx` | comp2의 φ=0, φ=90 컷. 없으면 `[]` |
| `max_theta`, `valid_angle_deg` | 컷·기준에 쓴 최대 표시 각도, 스캔 영역에서 구한 유효 각도 |
| `header` | `parse_nfd_file`이 읽은 헤더 (프로브, AUT, Roll 정보 등) |

사용 예: `[ff_results.frequency_ghz]` (주파수 벡터), `ff_results(2).E_comp1` (2번째 주파수의 comp1). **"Farfield 결과정리 코드"는 `main_nf2ff.m` 7번 섹션에 병합**합니다. 필요한 필드가 더 있으면 레코드 구성(`main_nf2ff.m` 4번 섹션)과 `ff_store.m` 머리말에 추가합니다.

### 5.4 그림 구성

- **근접장 Figure** (묶음당 1개): 측정한 편파마다 한 열. 윗줄 = 진폭 [dB] (측정한 편파 중 큰 쪽 최댓값을 공통 기준), 아랫줄 = 위상 [deg]. jet 컬러맵
- **원거리장 Figure** (묶음당 1개): [1] comp1 2D 맵, [2] comp2 2D 맵, [3] 주평면 컷
  - 맵은 `pcolor` (축이 균일하지 않을 수 있음). 축은 선택한 좌표계와 단위, 표시각(`max_theta`) 밖은 가장 낮은 색, 측정하지 않은 성분은 "not measured"
  - 컷: comp1 φ=0 (파랑 실선), comp1 φ=90 (빨강 파선), comp2 φ=0 (파랑 점선), comp2 φ=90 (빨강 점선). 가로축은 부호 있는 θ를 선택한 단위로 표시 (`/k0`이면 sinθ)
- PNG: 현재 폴더에 `<이름>_NF.png`, `<이름>_FF.png` (150 dpi)

### 5.5 Command Window 출력 (영어, 간결)

묶음마다 파일·주파수·프로브 거리·스캔·AUT·유효각·Roll 대응·근접장 피크와 가장자리 레벨, 원거리장 성분별 피크(dB, θ, φ)와 HPBW(φ=0, φ=90)를 출력하고, 마지막에 `ff_results` 목록(번호, 주파수, 이름, 파일)과 오류 수를 출력합니다.
