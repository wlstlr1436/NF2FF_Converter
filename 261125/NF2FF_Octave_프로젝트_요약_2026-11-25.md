# NF2FF(평면 근접장 → 원거리장) Octave 프로젝트 요약 (갱신본)

| 항목 | 내용 |
|---|---|
| 작성일 | 2026-11-25 (이전 요약 2026-11-16을 갱신) |
| 프로젝트 | 근접장-원거리장 변환 코드 |
| 목표 | PNFM-NFD 평면 근접장 측정 파일(`.nfp`)을 GNU Octave 11.3.0에서 원거리장으로 변환. 1차: 공편파/교차편파 패턴. 2차: 폴더 일괄 변환, 좌표계·단위·전계 성분 선택, 근접장/원거리장 그림 분리, 주파수별 결과 구조체. **3차: 변환 결과를 기존 프로그램(PNFM)이 읽는 `P_<이름>.plr.ffd` 파일로 내보내기 (Theta-Phi + LHCP-RHCP)** |
| 상태 | 1~3차 구현·검증 완료 (샌드박스 Octave 8.4.0, `test_nf2ff` 73개 항목 통과). **Octave 11.3.0 실행, 새 격자에서의 그림 확인, 기존 프로그램에서 `.ffd` 열기는 아직 안 됨** |
| 사용하는 파일 (15개) | `main_nf2ff.m`, `select_nfp_files.m`, `parse_nfd_file.m`, `nf2ff_dft.m`, `nf2ff_transform.m`(검증용), `vector_far_field.m`, `ff_grid.m`, `ff_components.m`, `ff_store.m`, `get_pattern_cuts.m`, `plot_nearfield.m`, `plot_farfield.m`, `test_nf2ff.m`, **`nf2ff_setup.m`(신규)**, **`ffd_write.m`(신규)** |
| 폐기 | `plot_results.m` (근접장·원거리장 분리로 쓰이지 않음. 삭제는 사용자가 직접) |
| 이번 갱신에서 바뀐 파일 | 신규 2개(`nf2ff_setup.m`, `ffd_write.m`), 수정 4개(`main_nf2ff.m`, `ff_grid.m`, `ff_components.m`, `test_nf2ff.m`). 나머지 9개는 변경 없음 |

---

## 0. 한눈에 보기

### 0.1 지금까지의 논의

- **1차 (2026-11-06 요약)**: 플랜 모드("분석·질문 → 계획서 → 승인 후 코드")로 진행. 컨텍스트의 마크다운(MATLAB/Python 평면 NF2FF 코드, 원통형·구형 코드 등)을 분석해 평면 전용 Octave 코드로 이식. 충실도는 B+C(프로브·cosθ 보정 + 직교 편파 2개 벡터 변환)로 결정, 기존 알고리즘 문제 1~4번은 수정 반영.
- **2차 (2026-11-11 요청, 11-16 요약)**: 근접장/원거리장 그림 분리, 폴더의 `.nfp` 일괄 변환, 좌표계·단위·전계 성분을 스크립트 상단 변수로 선택, 결과를 주파수별 구조체 `ff_results`에 저장(이후 "Farfield 결과정리 코드"를 받아 병합 예정).
- **3차 (2026-11-18~25, 이번)**: 기존 프로그램이 같은 측정(Temp_01_01, Temp_02_01)을 Theta-Phi + LHCP-RHCP로 변환해 만든 `P_Temp_01_01_P2.plr.ffd`, `P_Temp_02_01_P2.plr.ffd`와 같은 형식으로 파일을 내보내는 기능 추가.
  - GitHub 링크는 비공개(404)로 열 수 없어 사용자가 `.ffd` 2개와 `.nfp` 4개를 직접 업로드.
  - 분석 중 기준 `.ffd`가 구조 자료일 뿐 아니라 **값의 검증 자료**임을 확인. 같은 NF 데이터에서 규약(축 대응, LHCP/RHCP 정의)과 절대 이득 상수를 맞췄다.
  - 사용자 결정: 규약 정렬은 메인 전체에 반영(Q1=A), 이득은 3모드 선택형, 머리말 표는 선택형, 지원하지 않는 선택은 즉시 오류, 격자 변수는 그림·`ff_results`·`.ffd`가 공유, 설정용 클래스 `nf2ff_setup` 신설(기본값 = 붙여넣은 분석 설정). 이후 계획 승인.

### 0.2 지금까지의 작업

| 차수 | 구현 | 검증 |
|---|---|---|
| 1차 | `main_nf2ff`, `parse_nfd_file`, `nf2ff_transform`, `vector_far_field`, `get_pattern_cuts`, `plot_results`, `test_nf2ff` (실측 `.nfp` 구조 분석 후 7개 파일) | T1~T6 |
| 2차 | 신규 7개(`select_nfp_files`, `nf2ff_dft`, `ff_grid`, `ff_components`, `ff_store`, `plot_nearfield`, `plot_farfield`), 수정 4개(`main_nf2ff`, `vector_far_field`, `get_pattern_cuts`, `test_nf2ff`) | T1~T11, 변이 시험, 합성 `.nfp` 종단 실행 |
| 3차 | 신규 2개(`nf2ff_setup`, `ffd_write`), 수정 4개(`main_nf2ff`, `ff_grid`, `ff_components`, `test_nf2ff`). 규약 정렬(DFT 인자 교환, LHCP/RHCP 정의 교체), 격자 공유, 이득 3모드, 머리말 표 계산, 꼬리말 생성, 샘플 `.ffd` 2개 | T12~T14, T16 추가 (T7(c), T9 갱신), 변이 6종, `main_nf2ff` 통합 시나리오 7종 |

### 0.3 앞으로 할 일

**A. 사용자가 확인할 것 (우선순위 순)**

1. 변경·신규 파일 6개(`main_nf2ff.m`, `nf2ff_setup.m`, `ffd_write.m`, `ff_grid.m`, `ff_components.m`, `test_nf2ff.m`)를 교체하고 **Octave 11.3.0에서 `test_nf2ff` 실행** → `All tests passed.` 확인 (실패하면 `FAIL` 줄을 전달). T12~T14는 `Temp_01_01_P2.nfp`, `Temp_02_01_P2.nfp`와 기준 `.ffd` 2개(**점 표기 이름** `P_Temp_01_01_P2.plr.ffd`)가 같은 폴더에 있을 때만 실행된다. 없으면 SKIP.
2. **`main_nf2ff` 실행 → `P_<이름>.plr.ffd` 생성 → 기존 프로그램에서 열기.** 안 열리면 증상·오류 메시지를 전달. 의심 지점은 줄 끝(CRLF), 65409번째 줄(한글 요일), 경로 표기, 머리말 표, 격자 순서. 샌드박스에서 만든 샘플 2개를 함께 제공했다.
3. **그림 확인**: 새 기본 격자(Th −90:0.5:90 × Ph −90:1:90)에서 근접장/원거리장 그림과 PNG 저장. 샌드박스의 그래픽 렌더러가 동작하지 않아 그림 코드는 그래픽 호출을 비운 모의 환경에서 데이터 경로만 확인했다.
4. 기존 프로그램에서 우리 `.ffd`와 기준 `.ffd`를 겹쳐 보기 → 주빔 일치, RHCP(약한 성분)와 부엽 차이 확인.
5. **다른 조건의 측정**(다른 주파수·프로브·거리)이 있으면 같은 측정을 기존 프로그램으로 변환한 `.ffd`를 함께 주기 → 경험식 이득 상수 재검증 (현재 22.0/22.5 GHz 두 점에서만 확인).
6. 이전부터 남은 항목:
   - PNFM 매뉴얼의 좌표계·성분 정의 대조. 이번에 (kx, ky) 대응과 LHCP/RHCP는 기준 파일로 확정했지만 Azimuth-Elevation, Alpha-Beta, Horizontal-Vertical 성분은 기준 파일이 없어 미검증.
   - "Farfield 결과정리 코드" 전달 → `main_nf2ff.m` 7번 섹션에 병합.
   - `plot_results.m` 삭제.

**B. 입력이 오면 진행할 수 있는 작업**

| 작업 | 필요한 입력 | 구현 위치 |
|---|---|---|
| 다른 좌표계·성분의 `.ffd` 내보내기 (kx-ky, Az-El, Al-Be, Hor-Ver 등) | 해당 설정으로 만든 기존 프로그램의 `.ffd` 샘플 | 지원 조합 검사(main 1곳) + `ffd_write`의 고정 문구(열 이름, `Data File Format`, 좌표계·성분 플래그) |
| 한 편파로 되는 성분은 파일별로 "각각 사용" | 위 샘플 | 같은 곳 (지금은 LHCP-RHCP만이라 두 편파 필요) |
| `setup.sll_on = 0`일 때 벤더 파일 형식 확인 | `FF Side Lobe Level Cal. On = 0`으로 만든 `.ffd` | `ffd_write`의 부엽 표 (현재는 표 줄을 0으로 채움) |
| 빔폭(BW) 표 계산 | BW 플래그를 켠 `.ffd` | `ffd_write` (현재는 기준과 같이 항상 0, BW 플래그가 1이면 오류) |
| 절대 이득 공식 확정 | PNFM 매뉴얼의 이득 계산식 | `ffd_write`의 경험식 대체 |
| RHCP 잔차(0.4 dB rms) 원인 규명 | (추정: 벤더의 프로브 모델 차이) | `vector_far_field` (프로브 보정 변형 9종은 개선 없음) |

### 0.4 핵심 주의

1. **규약은 기준 `.ffd`에 맞춰져 있다 (Q1=A).** 기준 프로그램의 (kx, ky)는 `.nfp` 데이터의 (ky, kx)에 해당하므로 `nf2ff_dft`를 `(Ky_ff, Kx_ff)` 인자 순서로 호출한다. LHCP = (H + jV)/√2, RHCP = (H − jV)/√2이며 e^{+jωt} 가정에서는 IEEE 명칭과 L/R이 반대로 보인다. 그 결과 φ=0/φ=90 컷과 LHCP/RHCP 그림이 이전과 서로 바뀐다.
2. **절대 이득 상수는 경험식이다.** C = 31.726 + (헤더의 System Cal [dB])/2. 두 측정에서 0.001 dB 이내로 맞지만 근거를 모르고 조건이 두 개뿐이다. 실행할 때 `(empirical, verified at 22.0/22.5 GHz only)`로 표시된다.
3. **기본 격자가 바뀌었다.** 원거리장 격자는 `setup.ff_dft_*`(기본 −90:0.5:90 × −90:1:90)를 그림, `ff_results`, `.ffd`가 공유한다. 이전 격자(Theta-Phi −180:1:180 등)로 돌리려면 해당 범위 속성을 `[]`로 둔다.
4. **LHCP-RHCP는 두 편파가 필요하다.** 한 편파뿐인 묶음(P1만 있는 파일)은 기존 오류(`LHCP-RHCP needs both polarizations`)로 ERROR 표시 후 건너뛴다(그림도 함께).
5. 근접장 가장자리 절단 레벨이 최대 −21.3 dB라서 −30 dB 아래 부엽은 신뢰하기 어렵다. 유효각은 약 ±59.2°이고, 그 밖은 참고용이다 (격자는 ±90°까지 계산, 표시는 `max_theta = 60`).
6. 그림의 0 dB 기준은 "표시각 이내 두 성분 중 큰 쪽의 최댓값"이고, `.ffd`는 절대 이득 [dBi]다.
7. 클래스 파일(`nf2ff_setup.m`)을 고친 뒤에는 Octave가 옛 정의를 쓸 수 있어 `clear classes`가 필요하다. 설정값은 `main_nf2ff.m` 상단에서 `setup.속성 = 값;`으로 바꾼다.
8. 업로드된 기준 `.ffd`는 LF 줄 끝이고 한글이 깨져 있다(UTF-8로 재저장된 사본으로 보임). 원본이 CRLF·CP949인지는 확인할 수 없다.

---

## 1. 논의 요약 (시간순)

### 1.1 단계별 진행

| 단계 | 내용 | 결과 |
|---|---|---|
| 1. 1차 요청 | 컨텍스트의 마크다운 5개를 분석해 Octave 11.3.0용 NF2FF 코드 계획 작성. 플랜 모드(승인 전 코드 금지) | 분석·질문을 먼저 진행 |
| 2. 1차 분석 | 파일 역할 정리, 평면 전용 제안, 기존 코드 점검 6건, 충실도 A/B/C 제시 | 사용자 선택: **B + C**, 문제 1~4번 **수정 반영** |
| 3. 1차 확정 계획 | 알고리즘, 파일별 작업, 검증 T1~T6, 가정, 필요 입력 | 사용자 **승인**, 측정 `.nfp` 파일 참조 지시 |
| 4. 1차 구현 | `.nfp` 실제 구조 분석, 7개 파일 구현, Octave 8.4.0 검증 | 결과 보고 |
| 5. 1차 요약 | 논의·작업·할 일 정리 (2026-11-06) | 이전 문서 |
| 6. 2차 요청 (2026-11-11) | 근접장/원거리장 따로 그리기, `NF2FF의 설정 변수`(좌표계·DFT 크기와 범위·단위·전계 성분)로 선택, 선택한 폴더의 `.nfp` 전부 변환(P1만 있으면 P1, 둘 다 있으면 P2), 선택대로 플롯 | 분석·질문을 먼저 진행 |
| 7. 2차 분석·질문 | 코드 4곳 분석(한 Figure에 NF·FF 혼합, 파일 1개 고정, FFT 격자의 한계, 성분 변환 없음), 질문 2개 | 선택 방식 = **스크립트 상단 변수**. Roll 대응도 상단 변수로 해석 |
| 8. 정의 확인 | Remcom XFdtd 좌표계 문서로 Ludwig-2 각도 관계 확인 | (α,β), (A,E) 관계식 일치. (E,A) 벡터 변환식은 오류로 보여 기하에서 직접 유도 |
| 9. 2차 계획서 | 상단 변수, 처리 흐름, 파일별 변경, 정의 수식, 검증 기준, 승인 요청 3건 | 사용자 **"승인"** + 추가 요청: 원거리장 결과를 주파수별 struct에 저장, 나중에 결과정리 코드 병합 |
| 10. 2차 구현·검증 | 신규 7개, 수정 4개 | T1~T11 통과, 변이 시험·합성 `.nfp` 종단 실행 완료 |
| 11. 2차 요약 | 논의·작업·할 일 정리 (2026-11-16) | 이전 문서 |
| 12. 3차 요청 | 기존 프로그램의 `.plr.ffd`(Theta-Phi + LHCP-RHCP)와 같은 형식으로 내보내는 기능. GitHub 링크는 열 수 없어(404) `.ffd` 2개와 `.nfp` 4개를 직접 업로드 | 플랜 모드로 분석부터 진행 |
| 13. 기준 파일 분석 | 구조·서식·값의 의미 (4장) | 절대 이득 [dBi], 격자 Th −90:0.5:90 × Ph −90:1:90 등 |
| 14. 규약 대조 | 같은 `.nfp`를 우리 코드로 계산해 기준과 비교. 축 8가지 대칭 × Roll 교환 × 부호 × 켤레 = 64가지 탐색 | 축 대응과 LHCP/RHCP 정의를 확정. Total 잔차 0.004 dB, LHCP 위상 0.006° |
| 15. 질문 3개 | 규약 정렬 범위(Q1), 절대 이득 처리(Q2), 머리말 표 읽는 범위(Q3) | Q1=A, Q2·Q3=선택형으로 모두 구현 |
| 16. 확정 계획서와 수정 | 변수, 흐름, `ffd_write` 설계, 검증 기준, 승인 요청 | 사용자가 가정 6개를 수정(선택 연동, 격자 상단 설정, 편파 개수 규칙 등) |
| 17. 추가 결정 | 지원하지 않는 선택은 즉시 오류, 격자 변수는 같은 변수 사용, **설정용 클래스**(기본값 = 붙여넣은 분석 설정 블록) | 기본값 블록을 기준 꼬리말과 대조해 차이 3가지 보고 후 계획 갱신 |
| 18. 승인 | 갱신된 계획서 | 사용자 **"승인"** |
| 19. 3차 구현·검증 | 신규 2개, 수정 4개, 시험 추가, 변이·통합 시나리오 | 73개 항목 통과. 샘플 `.ffd` 2개 제공 |

### 1.2 컨텍스트·입력 파일의 역할

| 파일 | 내용 | 작업 |
|---|---|---|
| `measurement_data.md` | PNFM-NFD **평면** 스캔 샘플의 렌더링본 (63행 중 2행) | 입력 형식 참고 |
| `NF2FF_matlab.md` | 평면 NF2FF 5개 파일 | 1차 이식 기준 |
| `NF2FF_python.md` | 같은 알고리즘의 Python판 | 교차 확인용 |
| `NF2FFConverter.md` | 원통형·구형 NF2FF 클래스 + GUI·보정·보고서 | 제외 (데이터가 평면 스캔) |
| `Octave_호환용_코드.md` | 원통형 GUI 코드의 Octave 호환 수정 노트 | 참고만 |
| `NF2FF의 설정 변수` | FF 선택 항목: 좌표계별 DFT 크기·범위, 단위, 전계 성분 | 2차 선택 항목의 근거 |
| `Temp_01_01_P1/P2.nfp`, `Temp_02_01_P1/P2.nfp` | 실측 근접장 파일 2세트 (3장) | 입력 데이터, 시험 |
| `P_Temp_01_01_P2.plr.ffd`, `P_Temp_02_01_P2.plr.ffd` | 기존 프로그램이 같은 측정을 Theta-Phi + LHCP-RHCP로 변환한 결과 | 3차의 형식·값 기준, T12~T14 |
| 이전 요약 2개 | 2026-11-06, 2026-11-16 | 본 문서가 갱신 |

### 1.3 사용자가 내린 결정 (누적)

**1차**
- 충실도 **B + C**, 기존 알고리즘 문제 1~4번은 수정 반영.
- 제외 범위: 원통형·구형, GUI, 보고서, 불확도, 윈도우, 지향성(Directivity), CSV 내보내기.

**2차**
- 선택 방식은 폴더·좌표계·단위·성분을 스크립트 상단 변수로 지정 (GUI·대화상자 없음).
- 정의 대응(Azimuth-Elevation ↔ (A,E), Alpha-Beta ↔ (α,β)), Roll 대응 기본값(헤더 기준 + override 변수), 정리 사항(`plot_results.m`·`zero_padding_factor` 제거, PNG는 현재 폴더에 `<이름>_NF.png`, `<이름>_FF.png`)을 승인.
- 원거리장 결과를 주파수별 struct 배열에 저장하고, 나중에 "Farfield 결과정리 코드"를 병합.

**3차**
- 규약 정렬은 **메인 파이프라인 전체**(그림, `ff_results`, 내보내기)에 반영 (Q1=A).
- 절대 이득은 경험식, 사용자 상수, 피크 0 dB 상대값을 **모두 구현해 선택** (Q2).
- 머리말 요약표 범위도 선택 가능 (Q3) → `setup.sll_on`으로 구현.
- 내보내기는 지금은 **Theta-Phi + LHCP-RHCP만**, 추후 선택한 좌표계·성분으로 확장. 선택이 맞지 않으면 시작 시 **즉시 오류**로 중단.
- 격자는 그림·`ff_results`·`.ffd`가 **같은 변수**(`setup.ff_dft_*`)를 사용. 기준값은 Th −90:0.5:90 × Ph −90:1:90.
- 파일명 `P_<입력 .nfp 이름>.plr.ffd`, 현재 폴더(PNG와 같은 곳) 저장, 꼬리말의 `.nfp` 헤더 사본은 입력에서 바이트 그대로(CP949) 복사하고 줄 끝 공백만 제거, 줄 끝은 CRLF.
- 선택한 성분이 두 편파를 필요로 하면 두 편파가 모두 있는 묶음만 내보내고 하나뿐이면 오류 표시. 한 편파로 되는 성분은 파일별로 각각 사용(해당 지원 조합이 생길 때).
- **설정용 클래스**를 만들고 기본값은 붙여넣은 분석 설정 블록(Saving File Name ~ SatCom Spec)으로 사용.

### 1.4 주요 논점

**2차**

| 논점 | 검토한 안 | 결정과 이유 |
|---|---|---|
| 선택 UI | 대화상자 / 스크립트 상단 변수 / GUI 창 | **상단 변수** (사용자 선택) |
| 좌표계별 격자 계산 | FFT 결과를 interp2로 재표본 / 선택 격자점에서 직접 DFT | **직접 DFT**. FFT 격자는 약 50° 이상에서 1° 간격이 안 나오고, interp2는 가장자리에서 NaN이 번진다 |
| P1(편파 1개) 변환 | 없는 편파를 0으로 / 다른 가정 | 없는 편파의 스펙트럼을 0으로 두고 측정한 편파 쪽 성분만 표시 (주평면에서는 정확) |
| 결과 저장 구조 | 주파수를 키로 한 필드명 / 주파수 오름차순 구조체 배열 | **구조체 배열** (반복·정렬·필터가 쉽다) |
| 파일 하나가 잘못됐을 때 | 전체 중단 / 건너뜀 | **건너뛰고** `ERROR` 줄 출력 후 계속, 마지막에 오류 수 출력 |

**3차**

| 논점 | 검토한 안 | 결정과 이유 |
|---|---|---|
| 규약 정렬 범위 | A: 메인 전체 / B: 내보내기만 | **A**. 그림과 파일이 같은 규약이어야 겹쳐 볼 수 있다 |
| 절대 이득 | 경험식 / 사용자 상수 / 상대값 | 3모드 선택, 기본 경험식 (근거 불명, 두 점에서 검증) |
| 머리말 표 | `ffd_header_mode`("full"/"basic") / 벤더 항목 `sll_on` | **`sll_on`** 로 대체 (중복 변수 방지) |
| 지원하지 않는 선택 | 알림 후 건너뜀 / 즉시 오류 | **즉시 오류** |
| 격자 변수 | `.ffd` 전용 / 그림·`ff_results`와 공유 | **공유**. 범위 속성을 `[]`로 두면 좌표계별 기존 기본 격자 |
| 설정 항목의 위치 | 기존 변수를 클래스로 대체 / 기존 변수 유지 | **기존 변수 유지**. 선택 연동 속성은 내보낼 때 덮어쓴다 |
| 꼬리말 NFD 사본 | 템플릿 / 입력에서 복사 | 입력 `.nfp`에서 바이트 복사 (기준과 같고 CP949 보존) |
| 설정 클래스 형태 | struct 함수 / classdef | **classdef 값 클래스** (복사본을 바꿔도 원본 불변) |

---

## 2. 작업 원칙 (계속 유지할 것)

- 플랜 모드: 코드베이스 분석 → 마크다운 계획 → **승인 후에만 코드 작성**. 상세 답변 전에 추가·수정할 점을 먼저 확인. "분석·질문 → 계획서 → 승인 → 구현" 순서.
- 가정은 명시하고, 불확실하거나 해석이 여럿이면 임의로 고르지 않고 질문. 더 단순한 방법이 있으면 말하고 필요하면 반박.
- 최소 코드: 요청 밖 기능·추상화·설정 옵션 금지. 기존 코드는 필요한 부분만 수정하고 **변수·스타일을 임의로 바꾸지 않음**(기존 변수명 `E_nf`, `E_nf_y`, `E_ff`, `e_plane`, `h_plane`, `e_plane_cx`, `h_plane_cx`, `max_theta`, `dynamic_range`, `coord_system`, `angle_unit`, `field_component` 등 유지).
- Octave 고유 문법 사용(`endif`, `!`, `!=`, `++`, `printf`, `end_try_catch` 등). 주석은 한글로 자세하게, Command Window 출력은 영어로 간결하게.
- CP949가 섞인 파일을 다루는 코드는 `regexp`를 쓰지 않는다(`ostrsplit`, `strfind`, `sscanf`). 셀 리터럴 안에서는 함수 이름 뒤에 공백을 두지 않는다(공백이 요소를 가른다).
- 목표 기반 실행: 검증 기준을 먼저 정하고 통과할 때까지 반복. 시험이 실제로 오류를 잡는지 변이 시험으로 확인.
- 참고 자료: Octave 공식 문서(docs.octave.org, octave.sourceforge.io), instrument-control 패키지 문서, Keysight N52xxB 및 Copper Mountain Tech 도움말.
- 사용 환경: Windows(경로 예 `E:\Near-Field_To_Far-Field\files_261116`), Octave 11.3.0, Excel VBA도 사용.

---

## 3. 입력 데이터(`.nfp`) 분석

### 3.1 파일 형식

- 텍스트 파일, 줄 끝 CRLF, 한글은 **CP949**.
- 헤더는 `NFM Setup End` 줄에서 끝난다 (실측 파일은 239줄). 헤더 안에 AUT·프로브 S11 표와 System Calibration 표가 들어 있다.
- 그 뒤로 Roll 스텝마다 **[진폭 블록, 위상 블록]** 쌍이 이어진다.
- 블록 구성: `Para … Roll = 값` 줄, `Power[dB] Emax=…` 줄, `X[cm]-Y[cm] x1 … x63` 줄, Y 행 63개(각 행의 첫 열이 Y 좌표). 행 = Y, 열 = X.

### 3.2 파일 관계와 측정 2세트

| 파일 | 크기 | 스텝 |
|---|---|---|
| `Temp_01_01_P2.nfp` | 527줄 / 348 KB | Step 1: Roll 90°, Step 2: Roll 0° |
| `Temp_01_01_P1.nfp` | 383줄 / 179 KB | Roll 90° 한 개. P2의 Roll 90° 스텝과 배열이 완전히 동일 |
| `Temp_02_01_P2.nfp`, `Temp_02_01_P1.nfp` | 위와 같은 구성 | 같은 구성, 22.5 GHz |

같은 측정의 P1/P2가 둘 다 있으면 P2 하나로 충분하다.

| 항목 | Temp_01_01 | Temp_02_01 |
|---|---|---|
| 주파수 | 22.0 GHz (λ = 13.63 mm) | 22.5 GHz |
| System Cal [dB] | 13.51224 | 13.83062 |
| 프로브 S11 | −11.255 dB / −96.3° | −11.323 dB / −97.5° (AUT S11은 둘 다 −15 dB) |
| 근접장 피크 E//X / E//Y | −21.54 / −20.12 dB | −18.11 / −17.94 dB |
| 가장자리 절단 (피크 대비) | E//X 최대 −21.3 / 평균 −34.9 dB, E//Y 최대 −24.6 / 평균 −37.4 dB | E//X 최대 −21.7 / 평균 −36.2 dB, E//Y 최대 −21.2 / 평균 −36.0 dB |

공통: 프로브 OEWG-WR34-N(폭 4.318 mm × 높이 8.636 mm, `H-pol Roll Angle = 0°`), 프로브–AUT 거리 6 cm(4.4λ), AUT 96 × 96 mm(7.0λ, 주편파 HP, "X-밴드 표준혼 수평설치(E-plane 기준)"), 스캔 X·Y 각각 −14.88 ~ +14.88 cm, 스텝 0.48 cm(0.352λ), 63 × 63, Roll 축 `Start 90, Step 0, No. 2`(실제 위치 90°, 0°), `Cross Pol. NF Data Include = 1`, 유효각 θ = atan((L−D)/2d) ≈ 59.2° (L = 29.76 cm, D = 9.6 cm, d = 6 cm).

### 3.3 측정값 관찰

- 근접장 진폭이 **4-로브 구조**(오버모드 혼 특성으로 보임). 최대 로브가 (1.92, 1.92) cm에 있다. 헤더상 AUT 중심은 (0, 0).
- 노이즈 바닥은 피크 대비 약 −40 ~ −42 dB (하위 10 % 분위수) → **동적 범위 약 40 dB 안팎**.
- 보어사이트에서 |E//Y| / |E//X| = +0.06 dB, 위상차 약 −90.7° → 원편파에 가까운 관계. 기준 `.ffd`에서도 LHCP가 강한 성분이고 RHCP는 약 −23 dB 수준이다.
- `measurement_data.md`는 원본을 단순화한 렌더링본이다 (Step-2가 "Step −90, No. 1"로 적혀 있으나 원본은 "Step 0, No. 2").

---

## 4. 기준 `.ffd` 분석 (3차)

### 4.1 파일 구조 (65,863줄)

| 줄 | 내용 |
|---|---|
| 1~6 | 구분선, `PNFM FFD Version=2.41` + 시작/종료 시각(`MM/DD/YY   HH:MM:SS`), `PNFM-FFD File=` 경로 3개 토큰, 제목 |
| 7~12 | 피크 이득 표: Tot·LHCP·RHCP 3행 × (이득, RHCP/LHCP, 방향 6개 kx ky Az El Al Be, Th, Ph, AR, TA, P_Err, A_Err) |
| 13~19 | 빔폭 표 (기준 파일은 전부 0) |
| 20~43 | 부엽 표 3종: Peak Sidelobe, Main-plane kx, Main-plane ky |
| 44~56 | NFM 주요 변수: 주파수, 거리, Hor/Ver-NF 파일 경로, 데이터 점 수, X/Y 축 범위 |
| 57~61 | `Gain Pattern` 3줄 (Total, LHCP, RHCP 피크 이득, 500칸 고정폭) |
| 62~66 | `Data File Format = 1`, `No of Th[deg] = 361`, `No of Ph[deg] = 181`, 열 이름 줄 |
| 67~65,407 | 데이터 65,341줄 (361 × 181) |
| 65,408~65,624 | 분석 설정 217줄 (`NFM Analysis Setup Version=2.4`) |
| 65,625~65,863 | 입력 `.nfp` 헤더 사본 239줄 (`NFM Setup End`까지) |

### 4.2 데이터 블록

- 열: `Th[deg] Ph[deg] LHCP[dB] RHCP[dB] LHCP[deg] RHCP[deg] Total[dB]`. **Theta가 바깥 루프, Phi가 안쪽 루프.**
- 격자: Th −90:0.5:90 (361개), Ph −90:1:90 (181개). Th < 0은 φ + 180°와 같은 방향.
- 값은 **절대 이득 [dBi]**. Total = 10·log10(10^(L/10) + 10^(R/10)). |Th| = 90인 362점은 −200 dB, 위상 0.
- 서식은 7필드 × 17칸(E17.8): `  -.90000000E+002` = 공백 2칸 + 부호(또는 공백) + `.dddddddd` + `E` + 부호 + 3자리 지수. 앞의 0을 생략하고 0은 `.00000000E+000`.
- 머리말 표 숫자는 13칸 `F13.5`(앞의 0 생략, 예 `.24240`), 라벨은 13칸 좌측 정렬.

### 4.3 머리말 표 규칙 (기준 2개 파일에서 확인)

| 표 | 규칙 |
|---|---|
| 피크 이득 | Tot 행 = Total 최대점, LHCP 행 = LHCP 최대점, RHCP 행 = RHCP 최대점. 방향: kx=asin u, ky=asin v, Az=atan2(u,w), El=asin v, Al=asin u, Be=atan2(v,w). AR = 20log10((\|L\|+\|R\|)/\|\|L\|−\|R\|\|) (LHCP 우세면 음수), TA = (위상L − 위상R)/2를 (−90°, 90°]로 감음 |
| Peak Sidelobe | 8-이웃 극대 중 전역 피크를 뺀 최대 (피크 대비 dB) |
| Main-plane kx | 피크의 Phi 줄(Theta 방향) 위 1차원 극대와 양 끝점 중 피크를 뺀 최대 |
| Main-plane ky | 피크의 Theta 줄(Phi 방향) 위에서 같은 규칙 |

부엽 표 18행(레벨·방향)과 피크 이득 표 6행(AR, TA 포함)이 기준 2개 파일에서 모두 재현됐다. 레벨 끝자리 1 차이는 기준이 반올림 전 값으로 계산한 경계 사례다.

### 4.4 꼬리말

- 분석 설정 217줄 중 파일마다 달라지는 줄은 65411(`Saving File Name`), 65417(`Main NF Data File`), 65426(`Cross NF Data File`)이고, 65409는 기준 파일에서 변하지 않는 시각 문자열 줄(한글 요일 포함)이다.
- 성분 플래그(`FF … Comp.`, `Gain …`)는 선택한 성분만 1이다. 기준 파일은 LHCP·RHCP만 1이다.
- 입력 `.nfp` 헤더 사본은 줄 끝 공백만 제거되고 그대로다.

### 4.5 붙여넣은 기본 설정과 기준 꼬리말의 차이 (설정 클래스 기본값)

| 차이 | 내용 | 처리 |
|---|---|---|
| 값이 다른 14줄 | 기준은 `FF Hor/Ver/Az/El/Alpha/Beta/Theta/Phi Comp.` 8개와 `Gain Hor/Ver/Az/El/Alpha/Beta` 6개가 0 | 클래스 기본값(전부 1)은 보존, 내보낼 때 선택한 성분만 1로 덮어씀 |
| 블록에 없는 94줄 | `M-NF`/`C-NF` 범위 12줄, `Use Cross-Pol. in File` 2줄, `Reserved` 10줄, SatCom 뒤 MARS·Back-Projection·`End of NFM Analysis Setup` 70줄 | 고정 문구 또는 NF 데이터에서 자동 계산 |
| 표기 1줄 | 기준 `  X [cm]= 0` / 기본값 `  X [cm] = 0` | 기준 표기를 따름 |

### 4.6 규약 대조와 수치 일치

- **축 대응**: 기준의 (kx, ky)는 데이터 스펙트럼의 (ky, kx)다 (θ는 같고 φ는 90° − φ로 대응).
- **원편파 정의**: 기준의 LHCP = (H + jV)/√2, RHCP = (H − jV)/√2 (우리 기존 정의와 반대).
- 위상 규약(+j 커널, 거리 보정 e^{+j·kz·z0})과 Roll 대응(헤더 기준 roll 0 = E//X)은 기존 코드 그대로 맞았다. 이전 요약의 "위상 규약은 데이터로 확인할 수 없는 가정"은 기준 파일로 확인됐다.
- 시도 후 폐기한 것: 축 8가지 대칭 × Roll 교환 × 부호 × 켤레 64가지 조합 중 위 대응만 일치. 프로브 보정 변형 9종(보정 없음, cosθ 유무, a·b 교환 등)은 RHCP 잔차를 줄이지 못함.

| 항목 (피크 10 dB 이내) | Temp_01_01 | Temp_02_01 |
|---|---|---|
| Total 이득 잔차 평균 / 표준편차 | 0.0007 / 0.0043 dB | −0.0002 / 0.0044 dB |
| LHCP 위상 rms | 0.006° | 0.006° |
| 피크 위치 (Th, Ph) | 0.5°, 61° (기준과 동일) | 0.5°, 24° (기준과 동일) |
| RHCP 진폭 / 위상 rms (자기 피크 10 dB 이내, 참고) | 0.44 dB / 2.7° | 0.38 dB / 2.4° |

### 4.7 절대 이득 상수

우리 계산값(20·log10\|E\|)과 기준 dBi의 차이 C는 Temp_01_01에서 38.482 dB, Temp_02_01에서 38.641 dB이다. 물리식(프로브 개구 이득, System Cal, S11 불일치)은 두 주파수 사이의 변화를 0.09 dB 못 맞춘다. 대신 **C = 31.726 + System Cal/2**가 두 점에서 0.001 dB 이내로 맞아 경험식으로 채택했다. System Cal의 절반이 들어가는 이유와 주파수 의존이 없는 이유는 모른다.

---

## 5. 알고리즘 (구현 기준)

**좌표·규약**: 행 = Y, 열 = X. AUT 개구면 z = 0, 스캔면 z = d. 시간 규약 e^{+jωt}(위상이 거리에 따라 감소, VNA 관례), 푸리에 커널 e^{+j(kx·x + ky·y)}. 진폭 dB = 20·log10\|E\|. 방향 r̂ = (u, v, w) = (sinθcosφ, sinθsinφ, cosθ), (kx, ky) = k·(u, v). 격자 좌표는 **기준 프로그램의 축**이고 데이터에서는 (ky, kx)에 해당한다.

1. **복소장**: `E = 10^(dB/20) · e^{j·deg}`. 프로브 E//X = 헤더의 H-pol Roll 각도 스텝(또는 `hpol_roll_override_deg`), E//Y = 나머지 스텝. Roll 스텝이 하나(P1)면 그 편파 하나뿐.
2. **스펙트럼 (직접 DFT)**: `W = dx·dy·Σ E(x,y)·e^{+j(kx·x + ky·y)}`, 스캔 중심 샘플이 원점. **기준 규약에 맞춰 `nf2ff_dft`의 KX, KY 인자를 `(Ky_ff, Kx_ff)` 순서로 호출**한다.
3. **거리 보정**: `U = W · e^{+j·kz·d}`, `kz = √(k² − kx² − ky²)` (가시영역만, 밖은 NaN).
4. **프로브 보정**: `P1 = U1/G1`, `P2 = U2/G2`. G는 TE10 개구 전계 모델(무한 플랜지 가정). `G1 = b·sinc(kx·b/2)·(2a/π)·cos(ky·a/2)/(1 − (ky·a/π)²)`, `G2 = G1(ky, kx)`, a = 8.636 mm, b = 4.318 mm. 한 편파만 있으면 없는 편파의 스펙트럼을 0으로 둔다. 보정은 기준 좌표 (Kx_ff, Ky_ff)에서 평가한다.
5. **벡터 원거리장**: `Eθ = cosθ·(P1·cosφ + P2·sinφ)/k`, `Eφ = (−P1·sinφ + P2·cosφ)/k`.
6. **좌표계 선택** (`ff_grid`): 격자는 `setup.ff_dft_*` 범위(기본 −90:0.5:90 × −90:1:90), `[]`이면 좌표계별 기본 격자.

| 좌표계 | 기본 격자 (axis1 × axis2) | 방향 |
|---|---|---|
| kx-ky | −89:1:89 × −89:1:89 | u = sin a, v = sin b |
| Azimuth-Elevation | −89:1:89 × −89:1:89 | u = cosE·sinA, v = sinE, w = cosE·cosA |
| Alpha-Beta | −89:1:89 × −89:1:89 | u = sinα, v = cosα·sinβ, w = cosα·cosβ |
| Theta-Phi | Th −180:1:180 × Ph −90:1:90 | u = sinθcosφ, v = sinθsinφ, w = cosθ (θ<0은 φ+180°와 같은 방향, w≤0은 NaN) |

   범위를 바꿀 때는 0을 가운데 점으로 하는 대칭·홀수 점이어야 하고(`get_pattern_cuts`가 가운데 행/열을 φ=0·kx=0으로 가정), Theta-Phi는 Phi 끝값이 +90이어야 한다. 어기면 `nf2ff_setup.dft_axes`가 오류를 낸다.
7. **전계 성분 선택** (`ff_components`): comp1 = x편파(수평) 쪽, comp2 = y편파(수직) 쪽.

| 성분 (comp1, comp2) | 정의 |
|---|---|
| Horizontal-Vertical | Ludwig-3: H = Eθ·cosφ − Eφ·sinφ, V = Eθ·sinφ + Eφ·cosφ |
| Azimuth-Elevation | Ludwig-2 (A,E) 단위벡터에 투영 |
| Alpha-Beta | Ludwig-2 (α,β) 단위벡터에 투영 |
| **LHCP-RHCP** | **L = (H + jV)/√2, R = (H − jV)/√2 (기준 `.ffd`의 명명 규약. 3차에서 교체)** |

8. **단일 편파(P1) 처리**: E//X만 있으면 comp1만, E//Y만 있으면 comp2만 유효하다. LHCP-RHCP는 두 편파가 필요해서 해당 묶음은 `ERROR` 줄을 내고 건너뛴다.
9. **정규화와 컷**: 그림의 0 dB = 표시각(`max_theta`) 이내 두 성분 중 큰 쪽의 최댓값. 컷은 φ=0(`e_plane`)과 φ=90(`h_plane`) 두 주평면(Theta-Phi는 마지막 행이 φ=90). HPBW는 피크에서 바깥쪽으로 처음 −3 dB 아래가 되는 두 지점을 선형 보간.
10. **저장**: 묶음마다 레코드를 `ff_results`(주파수 오름차순 구조체 배열)에 넣는다.
11. **`.ffd` 내보내기** (3차): `ff_results`의 LHCP/RHCP 레코드를 `ffd_write`로 기준 형식 파일에 기록한다 (6.3).

**유도 메모**: 상반정리 결합식 `U1 = (G1/kz)[(k²−ky²)Tx + kx·ky·Ty]`, `U2 = (G2/kz)[kx·ky·Tx + (k²−kx²)Ty]`를 2×2로 풀면 5번의 회전 형태가 된다 (행렬식 = G1·G2·k², 가시영역에서 0이 아님).

---

## 6. 구현 결과물

### 6.1 파일 구성

| 파일 | 상태 | 시그니처 / 역할 |
|---|---|---|
| `main_nf2ff.m` | 수정 | 스크립트. 상단 변수와 `setup`, 선택값 검사, 폴더 스캔, 묶음별 루프(파싱 → 복소장 → DFT → 성분 → 컷 → 저장 → 그림 → 요약 → **6-1 ffd 내보내기**), 7번 섹션(결과 정리 자리) |
| `nf2ff_setup.m` | **신규** | classdef 값 클래스. 분석 설정 83개 속성, 메서드 `validate`, `dft_axes` |
| `ffd_write.m` | **신규** | `gain_offset_db = ffd_write (ffd_file, nfp_file, header, x_coords, y_coords, rec, setup, gain_mode, gain_offset_user_db, t_start, t_stop)` |
| `ff_grid.m` | 수정 | `ffg = ff_grid (coord_system, angle_unit, axis1, axis2)`. 축 인자는 선택(생략·`[]`이면 기본 격자) |
| `ff_components.m` | 수정 | LHCP-RHCP 식 교체, 주석 갱신 |
| `test_nf2ff.m` | 수정 | T1~T14, T16 (7장) |
| `select_nfp_files.m` | 유지 | `sel = select_nfp_files (folder)`. `_P1`/`_P2`를 뗀 이름으로 묶고 P2 > P1 > 접미사 없음 순으로 한 파일 선택 |
| `parse_nfd_file.m` | 유지 | `[header, x_coords, y_coords, amplitude_data, phase_data] = parse_nfd_file (filename)` |
| `nf2ff_dft.m` | 유지 | `U = nf2ff_dft (E_nf, x, y, z0, frequency, KX, KY)`. 임의 (kx,ky) 점에서 직접 DFT + 거리 보정 |
| `nf2ff_transform.m` | 유지 (메인 미사용) | 제로패딩 FFT. 테스트에서 DFT 검증 기준 |
| `vector_far_field.m` | 유지 | 프로브 보정 + 벡터 변환 |
| `ff_store.m` | 유지 | `ff_results = ff_store (ff_results, rec)`. 주파수 오름차순 정렬 |
| `get_pattern_cuts.m` | 유지 | 주평면 컷과 HPBW |
| `plot_nearfield.m`, `plot_farfield.m` | 유지 | 근접장/원거리장 그림과 PNG 저장 |

### 6.2 상단 변수와 설정 클래스

| 변수 | 기본값 | 의미 |
|---|---|---|
| `data_folder` | `E:\Near-Field_To_Far-Field\files_261116` | `.nfp` 폴더 (하위 폴더는 보지 않음) |
| `coord_system` | `"Theta-Phi"` | `"kx-ky"`, `"Azimuth-Elevation"`, `"Alpha-Beta"`, `"Theta-Phi"` |
| `angle_unit` | `"deg"` | `"deg"`, `"rad"`, `"/k0"` (그림 축 단위, `/k0`은 kx-ky만) |
| `field_component` | `"LHCP-RHCP"` | `"Horizontal-Vertical"`, `"Azimuth-Elevation"`, `"Alpha-Beta"`, `"LHCP-RHCP"` |
| `hpol_roll_override_deg` | `NaN` | NaN이면 헤더의 H-pol Roll, 숫자면 그 Roll에서 프로브 E//X |
| `export_ffd` | `1` | 1: `.ffd` 저장, 0: 저장 안 함 |
| `ffd_gain_mode` | `"empirical"` | `"empirical"`(경험식), `"constant"`(`ffd_gain_offset_db`), `"relative"`(Total 피크 0 dB) |
| `ffd_gain_offset_db` | `NaN` | `"constant"`일 때 쓰는 이득 상수 [dB] |
| `setup` | `nf2ff_setup ()` | 분석 설정. 예) `setup.ff_dft_x_step = 1;` |

`max_theta = 60`, `dynamic_range = 40`은 기존 자리(루프 안 4·5번 섹션)에 그대로 있다.

**`nf2ff_setup` 속성의 사용 방식**

| 속성 | 사용 방식 |
|---|---|
| `ff_dft_x/y_start·stop·step` | 활성. `ff_grid`의 격자(그림·`ff_results`·`.ffd` 공통). `[]`이면 좌표계별 기본 격자 |
| `sll_on` | 활성. 1이면 `.ffd` 부엽 표 3종 계산, 0이면 0으로 채움 |
| `ff_coordinate_system`, `ff_angle_unit` | 내보낼 때 Theta-Phi=3, deg=0으로 덮어씀 |
| `ff_comp_*`, `gain_*`, `use_main_nf`, `use_cross_nf`, `saving_file_name`, `main_nf_data_file`, `cross_nf_data_file` | 내보낼 때 선택값·실제 파일로 덮어씀 (클래스 값은 기본값일 뿐) |
| 나머지 | 기록 전용. 동작을 바꾸는 선택 항목(`ff_on`, `ff_method`, `nf_analysis_type`, `apply_tie_scan`, `probe_compensation_method`, `probe_component_application`, `change_probe_measurement_radius`, `ff_norm_on`, `bw_*`, `main_plane_cut`, `satcom_spec`)이 기본값에서 벗어나면 `validate`가 즉시 오류 |

### 6.3 실행 흐름

1. 선택값 검사 (모두 즉시 오류): `validate (setup)` → `dft_axes` → `ff_grid` → `ff_components` 이름 검사 → `export_ffd`=1이면 선택이 **Theta-Phi + LHCP-RHCP + deg**가 아닌 경우, 이득 변수가 잘못된 경우.
2. 묶음마다 [파싱 → Roll 대응으로 E//X, E//Y 배정 → 복소장 → 직접 DFT(인자 교환) → 프로브 보정 → 성분 변환 → 컷 → `ff_results` 저장 → 그림 → 요약 출력 → **6-1: `ffd_write`**]. 한 묶음에서 오류가 나면 `ERROR` 줄을 내고 다음으로 넘어간다.
3. 6-1은 `P_<입력 .nfp 이름>.plr.ffd`를 현재 폴더에 기록하고 영어 2줄을 출력한다 (파일명·점 수, 이득 상수).

### 6.4 `ffd_write` 동작

- 입력 검사 → `.nfp` 헤더 사본·System Cal 읽기 → 이득 상수 C 결정 → dB/위상 계산(무효점 −200 dB, 0°) → 피크·표 계산 → 머리말, 데이터(행렬 단위 `sprintf`), 꼬리말(설정부는 `setup`에서 생성) → 바이트 단위 기록(CRLF).
- 이득 상수: `empirical` C = 31.726 + System Cal/2, `constant` C = `ffd_gain_offset_db`, `relative` C = −(Total 최대 dB).
- 지원 조합은 Theta-Phi + LHCP-RHCP뿐이다. 확장 지점은 main의 지원 조합 검사 1곳과 `ffd_write`의 고정 문구(열 이름, `Data File Format`, 좌표계·성분 플래그).

### 6.5 `ff_results` 구조체

주파수 오름차순 구조체 배열이고, 필드는 `ff_store.m` 머리말과 같다 (`name`, `file`, `variant`, `frequency_hz/ghz`, `pol_measured`, `coord_system`, `angle_unit`, `field_component`, `axis1/2`, `disp1/2`, `label1/2`, `theta`, `phi`, `E_theta`, `E_phi`, `comp_names`, `E_comp1/2`, `ref_max`, `e_plane`, `h_plane`, `e_plane_cx`, `h_plane_cx`, `max_theta`, `valid_angle_deg`, `header`). 사용 예: `[ff_results.frequency_ghz]`, `ff_results(2).E_comp1`. 3차에서 필드 구성은 바뀌지 않았다 (격자와 성분 값만 새 규약).

### 6.6 그림 구성

- **근접장 Figure** (묶음당 1개): 측정한 편파마다 한 열. 윗줄 = 진폭 [dB], 아랫줄 = 위상 [deg].
- **원거리장 Figure** (묶음당 1개): comp1 2D 맵, comp2 2D 맵, 주평면 컷 (comp1 φ=0 파랑 실선, φ=90 빨강 파선, comp2 점선). 범례의 "XZ/YZ"는 원거리장 좌표 기준 표기이며 3차에서도 수정하지 않았다.
- PNG: 현재 폴더에 `<이름>_NF.png`, `<이름>_FF.png` (150 dpi).

### 6.7 Command Window 출력

묶음마다 파일·주파수·프로브 거리·스캔·AUT·유효각·Roll 대응·근접장 피크와 가장자리 레벨, 원거리장 성분별 피크와 HPBW를 출력한다. 3차에서 실행 머리말에 ` FFD export  : on, Th -90:0.5:90 x Ph -90:1:90 deg, gain empirical`, 묶음마다 ` FFD export  : P_<이름>.plr.ffd (361 x 181 pts)`와 ` Gain offset : 38.482 dB (empirical, verified at 22.0/22.5 GHz only)`, 마지막 요약에 ` FFD files   : P_<file>.plr.ffd` 줄이 추가됐다.

기본 실행 요약 (참고): Temp_01_01 LHCP 피크 0 dB (θ = 0.5°, φ = 61°), HPBW 6.99 (φ=0) / 7.02 (φ=90)°, RHCP 피크 −23.5 dB. Temp_02_01 LHCP θ = 0.5°, φ = 24°, HPBW 6.82 / 7.41°, RHCP −23.2 dB.

---

## 7. 검증

### 7.1 시험 항목 (`test_nf2ff.m`)

| ID | 내용 |
|---|---|
| T1 | 파서 (실측 `.nfp` 2개가 있을 때) |
| T2 | 방향·부호·빔폭 (공간영역 적분으로 만든 근접장) |
| T3 | 짝수/홀수 크기 |
| T4 | 프로브 개구 스펙트럼과 결합식 (두 가지 경로) |
| T5 | Ludwig-3 주평면 값 |
| T6 | 컷 추출 (부호 있는 theta, 가시영역만, 대칭) |
| T7 | 직접 DFT와 새 파이프라인 — (c)는 main과 같은 규약(인자 교환)으로 갱신, 틸트 피크는 φ=90 컷에서 확인 |
| T8 | 원거리장 좌표계 (격자, 부호, 단위, 둘째 컷) + **축 덮어쓰기** |
| T9 | 전계 성분 변환 — 원편파는 "Ey = −j·Ex가 LHCP"로 갱신 |
| T10 | 폴더 스캔과 P1/P2 선택 |
| T11 | 주파수별 결과 구조체 |
| **T12** | `.ffd` 숫자 서식 (E17.8, `printf %.7E`로 독립 생성한 기대 문자열) |
| **T13** | 쓰기 왕복: 기준 값으로 입력을 만들어 쓰고 기준과 비교 (머리말, 데이터 6열 바이트 동일, Total 열 3e-6 dB, 꼬리말 설정부, NFD 사본, 이득 모드 3종, `sll_on=0`, 격자 변형, 잘못된 입력 오류) |
| **T14** | 기준 대조: 같은 `.nfp`에서 main과 같은 순서로 계산해 쓰고 읽어 Total 이득 분포·LHCP 위상을 판정 (RHCP는 값만 출력) |
| (T15) | `main_nf2ff` 통합 실행 — 시험 파일에는 없고 별도 실행으로 확인 |
| **T16** | `nf2ff_setup`: 83개 기본값, `validate`, `dft_axes`, 값 클래스 |

### 7.2 결과 (샌드박스 Octave 8.4.0)

- `test_nf2ff`: **73개 항목 통과, 실패 0**.
- **변이 시험 6종**(LHCP/RHCP 식, 이득 상수, 가수 반올림, 시험 규약, Main-plane 끝점 후보, 데이터 열 순서)이 모두 시험에서 검출됐다.
- **쓰기 왕복**: 기준 값으로 다시 쓰면 데이터 6개 열이 65,341줄 바이트 동일, 꼬리말 설정부는 변수 줄 외 일치, NFD 헤더 사본은 입력 `.nfp`와 일치. Total 열과 표의 끝자리 1 차이는 기준이 반올림 전 값으로 계산하기 때문이다.
- **`main_nf2ff` 통합 시나리오 7종**: 기본 실행(`.ffd` 2개, 이득 상수 38.482/38.641 dB), `setup.ff_dft_x_step = 1`(181 × 181 파일, 머리말·꼬리말이 격자를 따름), 지원하지 않는 선택(kx-ky + export → 시작 시 오류), 내보내기 끔(kx-ky 정상), P1만 있는 폴더(ERROR 후 건너뜀), `relative`(Total 최대 0 dB), `constant` + NaN(시작 시 오류).
- `ffd_write` 한 파일 쓰기 약 0.6 초.
- **샘플**: 샌드박스에서 만든 `P_Temp_01_01_P2.plr.ffd`, `P_Temp_02_01_P2.plr.ffd` (각 7,932,844 bytes, CRLF). 경로 줄은 기준과 같은 `D:\TEST\...` 형식으로 치환했다.

### 7.3 검증 환경 메모

- 샌드박스에 Octave 8.4.0을 apt로 설치해 사용. 그래픽 렌더러(글꼴 로딩)가 동작하지 않아 `figure`/`print`를 비운 모의 함수로 그림 코드의 데이터·인덱싱 경로만 실행했다.
- 변경 전 기준선(기존 `test_nf2ff`)은 전 항목 통과였다.
- Octave 11.3.0 실행은 사용자 확인이 필요하다.

---

## 8. 알려진 한계·미확인

1. 기존 프로그램이 우리 `.ffd`를 여는지 확인하지 못했다 (줄 끝 CRLF, 65409번째 줄, 경로 표기가 의심 지점).
2. 경험식 이득 상수는 22.0/22.5 GHz, OEWG-WR34, 프로브 거리 6 cm에서만 검증됐다.
3. RHCP(약한 성분)가 기준과 0.4 dB rms, 2.5° 정도 다르다. 원인 미확인.
4. 지원 조합은 Theta-Phi + LHCP-RHCP + deg뿐이다. 다른 조합은 기준 샘플이 필요하다.
5. Horizontal-Vertical, Azimuth-Elevation, Alpha-Beta 성분은 벤더 정의와의 일치를 검증하지 못했다.
6. `sll_on = 0`일 때 벤더 파일이 표 줄을 0으로 두는지 생략하는지 모른다 (0으로 채우도록 구현).
7. 빔폭 표는 계산하지 않는다 (기준도 0). |L| = |R|이면 AR을 999.99999로 제한(기준에 사례 없음).
8. 다른 기본 격자를 쓴 `.ffd`는 기준 샘플이 없어 기존 프로그램이 읽는지 확인할 수 없다.
9. 기본 격자 변경으로 이전 실행과 그림의 격자가 다르다 (범위 속성 `[]`로 복원 가능).

---

## 9. 실행·파일 교체 방법

1. 같은 폴더에 15개 파일(2장 목록)을 둔다. 이번에 바꿀 파일은 `main_nf2ff.m`, `nf2ff_setup.m`(신규), `ffd_write.m`(신규), `ff_grid.m`, `ff_components.m`, `test_nf2ff.m`.
2. `main_nf2ff.m` 상단에서 `data_folder`, 선택값, `export_ffd`, `ffd_gain_mode`, `setup` 값을 정한다.
3. Octave에서 `clear classes`(클래스 파일을 바꾼 경우) 후 `main_nf2ff` 실행. 결과는 `ff_results`, 그림 `<이름>_NF.png`, `<이름>_FF.png`, 파일 `P_<이름>.plr.ffd`.
4. 시험은 같은 폴더에서 `test_nf2ff` (기준 `.ffd`는 점 표기 이름으로 두면 T12~T14 포함).
