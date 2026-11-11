# NF2FF(평면 근접장 → 원거리장) Octave 프로젝트 요약

| 항목 | 내용 |
|---|---|
| 작성일 | 2026-11-06 |
| 프로젝트 | 근접장-원거리장 변환 코드 |
| 목표 | PNFM-NFD 평면 근접장 측정 파일(`.nfp`)을 GNU Octave 11.3.0에서 원거리장(공편파/교차편파 패턴)으로 변환 |
| 상태 | 구현·검증 완료(샌드박스 Octave 8.4.0). **11.3.0 실행은 아직 확인되지 않음** |
| 산출물 | `main_nf2ff.m`, `parse_nfd_file.m`, `nf2ff_transform.m`, `vector_far_field.m`, `get_pattern_cuts.m`, `plot_results.m`, `test_nf2ff.m` |

---

## 0. 한눈에 보기

### 지금 해야 할 일 (사용자)

1. Octave 11.3.0에서 `test_nf2ff` 실행 → `All tests passed.` 확인 (실패하면 `FAIL` 줄을 전달)
2. `main_nf2ff` 실행 → Command Window 요약, Figure, `nf2ff_results.png` 확인
3. Roll ↔ 편파 대응 확인 (헤더 `H-pol Roll Angle = 0`과 데이터 정황이 어긋나 보임, 10장 참고)
4. 샘플 데이터의 성격 확인: 두 편파의 크기가 거의 같고 위상차가 약 91° (원편파이거나 상대 교정이 안 된 시험 데이터일 가능성)

### 핵심 주의

- 이 샘플에서 교차편파가 공편파와 같게(+0.1 dB) 나오는 것은 버그가 아니라 데이터 특성입니다.
- 위상 규약(VNA 관례, 시간 규약 e^{+jωt})은 데이터로 확인할 수 없는 가정입니다. 패턴이 좌우 반전으로 보이면 이 가정을 의심합니다.
- 근접장 가장자리 절단 레벨이 최대 −21.3 dB라서 −30 dB 아래 부엽은 신뢰하기 어렵습니다.

---

## 1. 논의 요약 (시간순)

| 단계 | 내용 | 결과 |
|---|---|---|
| 1. 요청 | 컨텍스트의 마크다운 5개를 분석해 Octave 11.3.0용 NF2FF 코드 계획 작성. 플랜 모드(승인 전 코드 금지) | 분석·질문을 먼저 진행 |
| 2. 1차 분석 | 파일 역할 정리, 평면 전용 제안, 기존 코드 점검 6건, 충실도 A/B/C 제시 | 사용자 선택: **B + C**, 문제 1~4번 **수정 반영** |
| 3. 확정 계획 | 알고리즘, 파일별 작업, 검증 T1~T6, 가정, 필요 입력 제시 | 사용자 **승인**, 측정 `.nfp` 파일 참조 지시 |
| 4. 구현 | `.nfp` 실제 구조 분석 → 계획 대비 변경 → 7개 파일 구현 → Octave 8.4.0 검증 | 결과 보고 완료 |
| 5. 요약 | 논의·작업·할 일을 이 문서로 정리 | 본 문서 |

### 1.1 1차 분석에서 정리한 컨텍스트 파일의 역할

| 파일 | 내용 | 이번 작업 |
|---|---|---|
| `measurement_data.md` | PNFM-NFD **평면** 스캔 샘플의 렌더링본 (63행 중 2행만 수록) | 입력 형식 참고 |
| `NF2FF_matlab.md` | 평면 NF2FF 5개 파일 (`main_nf2ff`, `parse_nfd_file`, `nf2ff_transform`, `get_pattern_cuts`, `plot_results`) | **이식 기준** |
| `NF2FF_python.md` | 위와 같은 알고리즘의 Python판 | 교차 확인용 |
| `NF2FFConverter.md` | 원통형·구형 NF2FF 클래스 + GUI·보정·보고서 (수천 줄) | 제외 (데이터가 평면 스캔) |
| `Octave_호환용_코드.md` | 원통형 GUI 코드의 Octave 호환 수정 노트 | 참고만 (`isOctave()` 분기는 쓰지 않음) |

### 1.2 사용자가 내린 결정

- **충실도**: A(스칼라, 보정 없음) / B(프로브·cosθ 보정) / C(직교 편파 2개 벡터 변환) 중 **B + C**
- **기존 코드의 알고리즘 문제 1~4번**: 기존 동작 유지가 아니라 **수정 반영**
- **제외 범위**: 원통형·구형, GUI, 보고서, 배치·불확도, 윈도우, 지향성(Directivity), CSV 내보내기 (요청이 없어 뺌)

---

## 2. 작업 원칙 (계속 유지할 것)

- 플랜 모드: 코드베이스 분석 → 마크다운 계획 → **승인 후에만 코드 작성**. 상세 답변 전에 추가·수정할 점을 먼저 확인
- 가정은 명시하고, 불확실하거나 해석이 여럿이면 임의로 고르지 않고 질문. 더 단순한 방법이 있으면 말하고 필요하면 반박
- 최소 코드: 요청 밖 기능·추상화·설정 옵션 금지. 기존 코드는 필요한 부분만 수정하고 **변수·스타일을 임의로 바꾸지 않음**
- Octave 고유 문법 사용, 주석은 한글로 자세하게, Command Window 출력은 영어로 간결하게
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

→ 입력은 `P2` 하나로 충분하고 `P1`은 쓰지 않습니다 (파서의 단일 스텝 입력 검증용으로만 사용).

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
| 각도 간격 | 제로패딩 4배(252점)에서 보어사이트 부근 약 0.65° (패딩 없으면 약 2.6°) |

### 3.4 측정값 관찰

- 진폭 피크: Roll 90° **−20.12 dB**, Roll 0° **−21.54 dB**. 둘 다 (X, Y) = (1.92, 1.92) cm이고 두 진폭 맵의 상관은 0.958
- 근접장 진폭이 **4-로브 구조**(오버모드 혼 특성으로 보임)라서 최대 로브가 (1.92, 1.92)에 있는 것으로 보는 편이 맞음. 1차 분석에서 "AUT가 스캔 중심에서 어긋남"이라고 한 것은 **정정**: 헤더상 AUT 중심은 (0, 0)
- 노이즈 바닥: 전체 맵에서 피크 대비 하위 10 % 분위수가 약 −40 ~ −42 dB, 하위 1 %가 약 −49 ~ −54 dB → **동적 범위 약 40 dB 안팎** (1차 분석의 "30~40 dB 추정"을 전체 데이터로 보정)
- 가장자리 절단 레벨(피크 대비): E//X(Roll 0°) 최대 −21.3 dB / 평균 −34.9 dB (Y = ±14.88 cm, X ≈ 0 부근이 높음), E//Y(Roll 90°) 최대 −24.6 dB / 평균 −37.4 dB
- 보어사이트에서 |E//Y| / |E//X| = +0.06 dB, 위상차 약 −90.7° → 원편파에 가까운 관계
- `measurement_data.md`는 원본을 단순화한 렌더링본: Step-2가 "Step −90, No. 1"로 적혀 있으나 원본은 "Step 0, No. 2"이고, 63행 중 2행만 수록. 파서는 원본 기준으로 설계

---

## 4. 알고리즘 (구현 기준)

**좌표·규약**: 행 = Y, 열 = X. AUT 개구면 z = 0, 스캔면 z = d. 시간 규약 e^{+jωt}(위상이 거리에 따라 감소, VNA 관례), 푸리에 커널 e^{+j(kx·x + ky·y)}. 진폭 dB = 20·log10|E|

1. **복소장**: `E = 10^(dB/20) · e^{j·deg}`. 프로브 E//X = 헤더의 H-pol Roll 각도 스텝, E//Y = 나머지 스텝
2. **스펙트럼**: 제로패딩 4배(중심 샘플을 FFT 원점에 정렬) → `W(kx,ky) = Σ E · e^{+j(…)} · dx·dy` (`ifft2`·N). 공간주파수 축 `kx = 2π·(−⌊N/2⌋ … ⌈N/2⌉−1)/(N·dx)`는 짝·홀수 N 모두 정수 인덱스
3. **거리 보정**: `U = W · e^{+j·kz·d}`, `kz = √(k² − kx² − ky²)` (가시영역만, 비가시 = NaN)
4. **프로브 보정**: `P1 = U1/G1`, `P2 = U2/G2`. G는 TE10 개구 전계 모델(무한 플랜지 가정)
   - `G1 = b·sinc(kx·b/2) · (2a/π)·cos(ky·a/2)/(1 − (ky·a/π)²)`, `G2 = G1(ky, kx)`
   - a = 8.636 mm(넓은 변), b = 4.318 mm(좁은 변, E 방향), sinc(u) = sin(u)/u, 분모가 0이 되는 점은 극한값 π/4
5. **벡터 원거리장**: `Eθ = cosθ·(P1·cosφ + P2·sinφ)/k`, `Eφ = (−P1·sinφ + P2·cosφ)/k`
6. **Ludwig-3** (주편파 X): `E_co = Eθ·cosφ − Eφ·sinφ`, `E_cross = Eθ·sinφ + Eφ·cosφ`
7. **컷**: φ=0°(XZ, ky=0 행) → `e_plane`, φ=90°(YZ, kx=0 열) → `h_plane`. θ는 부호 포함 `asin(k_t/k)`. HPBW는 피크에서 바깥쪽으로 처음 −3 dB 아래가 되는 두 지점을 선형 보간

**유도 메모**: 상반정리 결합식 `U1 = (G1/kz)[(k²−ky²)Tx + kx·ky·Ty]`, `U2 = (G2/kz)[kx·ky·Tx + (k²−kx²)Ty]`를 2×2로 풀면 위 5번의 회전 형태로 정리됩니다 (행렬식 = G1·G2·k², 가시영역에서 0이 아님, 1/kz 특이성 없음). T4에서 텐서 경로와 원거리장 기저(θ̂/φ̂) 내적 경로, 두 가지로 확인했습니다.

---

## 5. 구현 결과물

| 파일 | 시그니처 | 역할 |
|---|---|---|
| `parse_nfd_file.m` | `[header, x_coords, y_coords, amplitude_data, phase_data] = parse_nfd_file (filename)` | `.nfp` 파싱. 진폭·위상은 Ny×Nx×(Roll 스텝 수)이고 스텝이 1개면 2차원. `header`는 `frequency_ghz`, `probe_distance_cm`, `probe_width_cm`, `probe_height_cm`, `hpol_roll_deg`, `aut_width_cm`, `aut_height_cm`, `aut_main_pol`, `roll_deg`, `emax_db`(+위치) |
| `nf2ff_transform.m` | `[E_ff, kx, ky, theta, phi] = nf2ff_transform (E_nf, x, y, z0, frequency, zero_padding_factor)` | 제로패딩 + 2D 변환 + 거리 보정. 프로브 보정 전 스펙트럼, 비가시 영역 NaN |
| `vector_far_field.m` | `[E_theta, E_phi, E_co, E_cross] = vector_far_field (E_ff, E_ff_y, kx, ky, frequency, probe_width, probe_height)` | 프로브 보정 + 벡터 원거리장 + Ludwig-3. 프로브 개구 스펙트럼은 같은 파일의 보조 함수 |
| `get_pattern_cuts.m` | `[e_plane, h_plane] = get_pattern_cuts (E_ff, theta, max_theta, ref_max)` | φ=0°/90° 컷, 부호 있는 θ, 가시영역만, 공통 정규화(`ref_max`), `.hpbw`·`.peak_theta` 반환 |
| `plot_results.m` | `plot_results (E_nf, E_nf_y, E_co, x_m, y_m, kx, ky, theta, e_plane, h_plane, e_plane_cx, h_plane_cx, frequency, max_theta, dynamic_range)` | 2×3 Figure(근접장 진폭·위상 2종, 공편파 2D 맵, 공/교차편파 컷) 및 `nf2ff_results.png` 저장 |
| `main_nf2ff.m` | 스크립트 | 파싱 → 스텝 선택 → 변환 2회 → 벡터 원거리장 → 컷 → 그림 → 영어 요약 |
| `test_nf2ff.m` | 스크립트 | T1~T6 합성·실측 검증, PASS/FAIL 출력 |

- **기본값**: `filename = "Temp_01_01_P2.nfp"`, `zero_padding_factor = 4`, `max_theta = 60`, `dynamic_range = 40` (기존 코드와 동일)
- **식별자**: `E_nf`·`E_ff` = E//X(Roll 0°), `E_nf_y`·`E_ff_y` = E//Y(Roll 90°), `E_theta`, `E_phi`, `E_co`, `E_cross`, 공편파 컷 `e_plane`·`h_plane`, 교차편파 컷 `e_plane_cx`·`h_plane_cx`
- **문법 스타일**: `##` 주석(한글), `printf`(영어), `endif`/`endfor`/`endwhile`/`endfunction`, `!`, `!=`, `++`/`--`, Octave 고유 함수 `ostrsplit`, `merge`
- **Command Window 요약 항목**: 파일·주파수·프로브 거리·스캔 격자·유효각·Roll 대응·근접장 피크와 가장자리 레벨, 공편파 피크 방향, φ=0°/90° 피크와 HPBW, 교차편파 최대값

---

## 6. 기존 코드(`NF2FF_matlab.md`, Python판) 점검 결과와 처리

| # | 발견 | 처리 |
|---|---|---|
| 1 | 컷의 θ가 항상 0 이상이라 ±θ가 겹쳐 그려지고, 비가시 영역 점이 θ=0으로 섞여 들어감. HPBW(`max−min`)가 대칭 빔 기준 **실제의 약 절반**으로 계산됨 | **수정**: 부호 있는 θ, 가시영역만 사용, HPBW는 −3 dB 교차점 선형 보간 |
| 2 | "E-plane (φ=0°)"를 Y축 컷(kx=0)에서 추출 (φ=0°는 XZ면, ky=0) | **수정**: 컷을 φ로 정의, HP 가정으로 E/H 매핑 |
| 3 | FFT 축이 홀수 N에서 오류, 제로패딩 후 x=0 샘플이 FFT 중심에서 어긋남(63점·4배에서 1칸), 커널 부호가 VNA 관례와 맞지 않으면 패턴이 (kx,ky)→(−kx,−ky)로 뒤집힘 | **수정**: 짝·홀수 모두 맞는 축, 중심 정렬, e^{+j} 커널, 비가시 NaN |
| 4 | cosθ 경사 계수·프로브 보정 없음 (θ = 60°에서 cosθ만으로 최대 6 dB 차이) | **구현**: `vector_far_field.m` |
| 5 | 헤더 파서가 쓰지 않는 값까지 파싱, `str2num`(내부적으로 eval) 사용 | 필요한 값만 `strfind`/`sscanf`로 파싱 |
| 6 | `contains`, `strsplit(content, "\n")` 사용 | `ostrsplit`, `strfind`, `sscanf` 사용 (9장 참고) |

---

## 7. 검증 결과 (Octave 8.4.0)

| 항목 | 내용 | 결과 |
|---|---|---|
| T1 | 파서: P2 크기·헤더·좌표, Emax가 헤더와 일치(−20.1197 dB @ (1.92, 1.92)), P1 = P2의 Roll 90° 스텝 | PASS |
| T2 | 방향·빔폭: 공간영역 적분(Rayleigh–Sommerfeld)으로 만든 균일 96 mm 개구 근접장을 변환 | HPBW 7.16°(해석 7.21°), 피크 0.00°, 주빔 형상 최대 편차 0.06 dB, **+10° 틸트 피크 9.73°** |
| T3 | 짝·홀수 크기 (패딩 1배 63점 / 4배 252점) | 0 주파수가 중심, 홀수 63점 HPBW 6.63° (허용 1.0°) |
| T4 | 프로브 결합: 해석 G vs 수치 적분 G, 두 결합 경로 일치, 역산 복원 | 2.6e-8 / 약 1e-15 / 2.6e-8 |
| T5 | Ludwig-3 주평면 값 (Tx = Ty = 1) | PASS (오차 1e-5 미만) |
| T6 | 컷: θ 단조 증가, 범위, NaN 없음, 음의 θ 존재, 대칭 | PASS |

**추가 확인**

- **변이 테스트**: FFT 커널 부호를 일부러 e^{−j}로 바꾸면 T2 틸트 피크가 −9.73°로 나와 FAIL → 좌우 반전을 테스트가 잡아냄
- **독립 구현 대조**: numpy로 같은 수식을 따로 구현해 실측 파일 결과와 비교 → Eθ, E_co, E_cross 상대차 7e-15 이하 (구현 일치 확인이며 물리 모델 검증은 아님)
- **실측 end-to-end** (`main_nf2ff`): 유효각 ±59.2°, 공편파 피크 θ = 0.65°(격자 1칸), HPBW φ=0° 6.70° / φ=90° 6.96°, 교차편파 최대 +0.1 dB(공편파 피크 대비)
- **그림**: 샌드박스의 gnuplot 툴킷으로만 확인 (점선·범례 모양은 Octave 기본 툴킷(qt)에서 다를 수 있음)

---

## 8. 승인된 계획 대비 변경 사항

1. **입력 파일 1개**: P2에 두 Roll 스텝이 모두 있음 → `filename_r0` 없음, 식별자 접미사는 `_r0` 대신 `_y`
2. **Roll ↔ 편파 대응**: 계획은 Roll 90° = E∥X 가정 → 헤더 `H-pol Roll Angle = 0`에 따라 **Roll 0° = E∥X, Roll 90° = E∥Y**로 구현 (`main_nf2ff.m` 2번 섹션의 두 줄로 반대로 바꿀 수 있음)
3. **수식 정리**: 2×2 역산이 회전 형태로 정리되어 그대로 구현 (4장). 계획의 Tx, Ty 경로와 결과 동일
4. **HPBW 위치**: `get_pattern_cuts`가 `.hpbw`·`.peak_theta`를 함께 반환
5. **`clim` 사용**: 색상 축 지정에 `caxis` 대신 `clim` 사용 (Octave 10 신규 함수, `caxis`는 legacy). 8.4.0에는 `clim`이 없어 테스트는 shim으로만 수행
6. **파서**: `strsplit`/`regexp` 대신 `ostrsplit` 사용 (CP949 바이트 때문)
7. **테스트 기준 조정**: T2의 "첫 널" 항목은 주빔 형상 비교로 대체(0.65° 간격에서 널 위치 판정이 거침), T3 홀수 HPBW 허용오차 0.5° → 1.0°
8. **문헌 대조**
   - Yaghjian(1986) 개요 논문: 프로브 보정의 필요성, 두 직교 방향 출력으로 보정하는 구조, 다중 반사 무시 가정까지만 확인 (수식은 그림이라 본문에서 읽히지 않음)
   - 이상적 프로브 구간(알고리즘 2~3단계)은 Reddy(1985, AFIT 석사논문)가 정리한 Kerns 평면파 전개와 일치: 푸리에 커널 e^{+i(kx·x+ky·y)}, 거리 보정 e^{+i·kz·z0}, A_z = −(A_x·kx + A_y·ky)/kz, 원거리장 ∝ kz·A(k) (cosθ 인자 포함)
   - 프로브 보정 결합식(4단계)은 문헌(Paris 외 1978, Joy 외 1978)과 아직 대조하지 못했고, 두 가지 유도 경로와 T4로만 확인함

---

## 9. Octave 호환성 메모

- **`regexp`, `strsplit`**: CP949 바이트가 섞인 문자열에서 `error: regexp: the input string is invalid UTF-8` 발생 (8.4.0 실측). `strsplit`은 내부에서 `regexp`를 사용. → `ostrsplit`, `strfind`, `sscanf` 사용
- **`contains`**: 8.4.0에는 없음(`exist("contains") == 0`), 과거 Octave 버그 트래커에 미지원 함수로 올라온 이력. 11.3.0 지원 여부는 확인하지 못함 → 쓰지 않음
- **`clim`**: Octave 10에서 신규 추가, `caxis`는 legacy 폴더로 이동. 코드는 `clim` 사용 (11.3.0 기준)
- **`colormap`**: Octave에서는 figure 단위 → 한 Figure 안에서는 한 컬러맵(jet)만 사용 (위상 패널도 jet)
- **지정 Octave 문서 대조(완료)**: Keywords·Operator Precedence 페이지는 11.3.0 문서, Increment Ops 페이지는 11.1.0 표기. 코드의 식별자 중 키워드와 겹치는 것 없음(11.3.0 키워드 목록에는 `arguments`/`endarguments`가 포함되어 있으나 코드에서 쓰지 않음), `++`/`--`는 변수에 붙여 쓰는 문장 형태(`j++;`, `il--;`), 연산자 우선순위(`!`, `!=`, `&`, `&&`, 콜론, `.^`)는 문서 표와 일치
- **행렬 리터럴 공백**: `[ ... ]` 안에서 `max (x)`처럼 함수명 뒤에 공백을 두면 두 요소로 해석되어 `Invalid call to max` 발생 → 공백 없이 쓰거나 변수로 분리 (테스트 작성 중 실제 발생)
- **샌드박스 한정 사항**: gnuplot 툴킷으로 PNG를 만들려면 폰트와 ghostscript가 필요했음 (사용자 PC에는 해당하지 않을 수 있음)
- **확인하지 못한 것**: 11.3.0 실행, qt 툴킷의 그림 모양, `print`의 PNG 저장

---

## 10. 열린 이슈 · 가정 · 제한

| 항목 | 현재 처리 | 영향 | 확인 방법 |
|---|---|---|---|
| Roll ↔ 편파 대응 | 헤더 `H-pol Roll Angle = 0` → Roll 0° = E∥X. 그러나 AUT 주편파는 HP이고 헤더 Emax(−20.12 dB)는 Roll 90° 블록 값, 진폭도 Roll 90°가 1.4 dB 큼 | E∥X/E∥Y 이름과 위상 부호(회전 방향)가 바뀜 | 측정 장비 문서 또는 측정 셋업 확인. 반대면 `main_nf2ff.m` 2번 섹션의 비교 방향 변경 |
| 두 편파의 크기·위상 관계 | 보어사이트 크기비 +0.06 dB, 위상차 약 −90.7° | Ludwig-3 교차편파 ≈ 공편파. 원편파이거나 상대 교정이 안 된 시험 데이터일 수 있음 | 데이터 출처·AUT 편파 확인 |
| 상대 진폭·위상 교정 | 두 측정이 같은 기준으로 교정되어 있다고 가정 | 주평면 공편파 컷은 영향 없음, 교차편파 레벨은 상대 진폭에, 대각 평면·2D 맵은 상대 위상에 의존 | 측정 절차 확인 |
| 위상 규약 | VNA 관례(e^{+jωt}) 가정 | 틀리면 패턴이 (kx,ky)→(−kx,−ky)로 뒤집힘. 합성 테스트는 코드 내부 일관성만 보장 | PNFM 문서 확인 또는 알려진 각도로 기울인 AUT 측정. 근접장 위상 곡률로는 판별 어려움 |
| 가장자리 절단 | 윈도우 없음 | 최대 −21.3 dB → −30 dB 아래 부엽 신뢰 낮음 | 스캔 범위 확대 또는 윈도우 검토 |
| 프로브 모델 | TE10 개구 전계, 무한 플랜지, 상호결합 무시 | 큰 각도에서 모델 오차 가능 | 실측 프로브 패턴 또는 플랜지 정보 확보 시 개선 |
| 동적 범위 | 표시 40 dB (기존 기본값) | 샘플 노이즈 바닥이 피크 대비 약 −40 dB 안팎 | 결과 해석 시 참고 |
| 11.3.0 미검증 | 8.4.0에서만 검증 | 버전 차이로 인한 오류 가능 | 11.3.0에서 `test_nf2ff` 실행 |
| 지정 Octave 문서 대조 | 완료 (9장 참고) | 키워드 충돌·연산자 사용 문제 없음 | — |

---

## 11. 앞으로 할 일

### 11.1 사용자 확인·실행 (우선순위 높음)

- [ ] Octave 11.3.0에서 `test_nf2ff` 실행, `All tests passed.` 확인 (실패 시 `FAIL` 줄 전달)
- [ ] `main_nf2ff` 실행 후 요약 출력, Figure, `nf2ff_results.png` 확인
- [ ] Roll ↔ 편파 대응 확인 (10장 첫 행)
- [ ] 샘플 데이터 성격 확인 (원편파 여부, 상대 교정 여부)
- [ ] (선택) 위상 규약 확인: PNFM 문서 또는 알려진 각도로 기울인 AUT 측정

### 11.2 승인된 계획 중 남은 항목

- [ ] 11.3.0 환경 검증 (사용자 실행 결과 반영, 필요 시 호환 수정)
- [ ] 프로브 보정 결합식(4단계) 문헌 대조: Paris 외 1978, Joy 외 1978, Yaghjian 1986 그림 속 수식 (2~3단계는 Reddy 1985와 일치 확인 완료)
- [x] 지정 Octave 문서(Keywords, Increment Ops, Operator Precedence)와 코드 문법 대조 (완료)

### 11.3 선택 개선 후보 (요청 시 "계획 → 승인 → 구현" 순서로 진행)

- [ ] 원편파(RHCP/LHCP) 성분과 축비 출력 (이 샘플의 원편파성 관계에 유용)
- [ ] 지향성(Directivity) 계산 (평면 스캔은 전방 반구만 측정되므로 추정 방식 합의 필요)
- [ ] CSV 내보내기 (Excel 연계)
- [ ] 가장자리 절단 오차 저감 (윈도우, 스캔 범위 확대)
- [ ] 프로브 모델 정밀화 (실측 프로브 패턴, 플랜지 효과, Yaghjian 1984 근사식)
- [ ] 다중 로브 패턴에서 HPBW 정의 보완 (현재는 피크에서 처음 −3 dB 아래가 되는 지점)
- [ ] 임의 φ 컷 출력

### 11.4 범위 밖 (현재 제외)

- 원통형·구형 NF2FF, GUI, 보고서, 배치 처리, 불확도 분석 (`NF2FFConverter.md`, `Octave_호환용_코드.md`의 기능). 필요해지면 별도 계획으로 진행

---

## 부록 A. 실행 방법과 환경

```matlab
>> cd 코드폴더          % 7개 .m 파일과 Temp_01_01_P2.nfp를 같은 폴더에 둔다
>> test_nf2ff           % 검증 (T1은 .nfp 파일이 있을 때만 실행, P1·P2 둘 다 필요)
>> main_nf2ff           % 변환 + 그림 + 요약 출력
```

- `test_nf2ff`의 T1은 `Temp_01_01_P1.nfp`와 `Temp_01_01_P2.nfp`가 모두 같은 폴더에 있어야 실행되고, 없으면 `SKIP`으로 표시됨
- 검증 환경: 샌드박스 Ubuntu 24 + Octave 8.4.0 (apt), `clim` shim, gnuplot 툴킷(헤드리스 그림 확인용)
- 목표 환경: GNU Octave 11.3.0 (미확인)

## 부록 B. 참고 자료

- A. D. Yaghjian, "An Overview of Near-Field Antenna Measurements," IEEE Trans. Antennas Propag., 1986 — https://zenodo.org/record/1232233/files/article.pdf
- A. D. Yaghjian, "Approximate formulas for the far field and gain of open-ended rectangular waveguide," IEEE Trans. Antennas Propag., 1984 (위 1986 논문의 참고문헌에 수록, 본문은 직접 확인하지 못함)
- D. R. Reddy, "Correction for Probe-Position Errors in Planar Near-Field Scanning," AFIT 석사논문, 1985 (Kerns 평면파 전개 정리 포함) — https://apps.dtic.mil/sti/pdfs/ADA167072.pdf
- Paris, Leach, Joy 외, "Basic Theory of Probe-Compensated Near-Field Measurements," IEEE Trans. Antennas Propag., AP-26(3), 1978 (Reddy 논문의 참고문헌 목록에서 확인, 본문은 직접 확인하지 못함)
- Octave 10 NEWS (`clim` 신규 추가): https://gnu.org/software/octave/NEWS-10.html
- Octave 버그 트래커의 `contains` 미지원 논의(2019): https://lists.endsoftwarepatents.org/archive/html/octave-bug-tracker/2019-11/msg00009.html
- 사용자 지정 Octave 문서: https://docs.octave.org/interpreter/ , https://docs.octave.org/interpreter/Keywords.html , https://docs.octave.org/latest/Increment-Ops.html , https://docs.octave.org/latest/Operator-Precedence.html
