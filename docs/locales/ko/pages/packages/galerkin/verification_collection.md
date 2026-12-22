# 검증 문제 모음: 직접 돌려 보는 공개 문제

[English](../../../../../packages/galerkin/verification_collection.md) | **한국어**

여기 있는 문제에는 모두 공개된 답이 있습니다. 문제마다 짧은 스크립트 하나가 문제를 풀고, 계산값을 공개된 값 옆에
출력합니다. 스크립트는 `galerkin`의 공개 함수만 씁니다. 읽기 쉽게 썼으니, 하나를 복사해 형상을 바꾸면서 자기 모델을
시작해도 됩니다. 다른 공개 문제는 [공개 기준값 벤치마크](public_benchmarks.md)에 있고, 아래 표는 두 쪽의 문제를 모두 담습니다.

## 하나 돌려 보기

패키지를 설치한 환경([시작하기](../../getting-started/index.md))에서, 저장소 루트에서 실행합니다.

```sh
python examples/galerkin/verification_radiating_bar.py
```

- 옵션이 없으면 이 쪽에 실린 메시 사다리 전체를 풉니다.
- `--quick`은 시험에서 쓰는 짧은 사다리를, `--smoke`는 가장 성긴 메시 하나만 풉니다.
- `--json FILE`은 숫자를 파일로도 저장합니다.
- `python examples/galerkin/verification_common.py`는 문제 목록을 출력합니다.

## 분야별 전체 문제

«이 쪽» 문제는 아래 절로 연결되고, 나머지는 [공개 기준값 벤치마크](public_benchmarks.md)에 있습니다.

| 분야 | 문제 | 스크립트 |
|---|---|---|
| 구조 | [NAFEMS LE1: 타원 막](public_benchmarks.md) | — |
| 구조 | [NAFEMS LE10: 두꺼운 판](public_benchmarks.md) | — |
| 구조 | [구리 막을 입힌 실리콘 띠의 측정 휨](public_benchmarks.md) | — |
| 열 | [NAFEMS T2: 끝에서 복사하는 막대](#nafems-t2-끝에서-복사하는-막대) (이 쪽) | [`verification_radiating_bar.py`](../../../../../../examples/galerkin/verification_radiating_bar.py) |
| 열 | [NAFEMS T3: 끝 온도가 진동하는 막대](#nafems-t3-끝-온도가-진동하는-막대) (이 쪽) | [`verification_transient_bar.py`](../../../../../../examples/galerkin/verification_transient_bar.py) |
| 열 | [NAFEMS 축대칭 과도: 표면을 가열한 원통](#nafems-축대칭-과도-표면을-가열한-원통) (이 쪽) | [`verification_cylinder_heating.py`](../../../../../../examples/galerkin/verification_cylinder_heating.py) |
| 열 | [NAFEMS 축대칭 정상: 일부 구간을 가열한 고리](#nafems-축대칭-정상-일부-구간을-가열한-고리) (이 쪽) | [`verification_heated_annulus.py`](../../../../../../examples/galerkin/verification_heated_annulus.py) |
| 열 | [NAFEMS T4: 대류가 있는 전도](public_benchmarks.md) | — |
| 유동 | [Schäfer–Turek 2D-1, 3D-1Z: 원기둥을 지나는 유동](public_benchmarks.md) | — |
| 유동 | [Re = 1000 덮개 구동 공동](public_benchmarks.md) | — |
| 연성 | [Timoshenko 바이메탈 띠](public_benchmarks.md) | — |
| 연성 | [NAFEMS LE11: 고체의 열응력](public_benchmarks.md) | — |

## 결과를 읽는 법

- **공개된 값의 출처.** 원 보고서는 대부분 판매되거나 자유롭게 볼 수 없어 우리가 읽지 못했습니다. 절마다 숫자를 가져온
  문서를 적었습니다. «…이 인용한 NAFEMS 목표값»은 그 문서의 인용이라는 뜻이고, NAFEMS가 이 소프트웨어를 확인했다는 뜻이
  아닙니다. 숫자만 인용했습니다.
- **기준.** 허용 오차와 메시 사다리는 첫 실행 전에 정했습니다. 범위를 벗어난 기준도 숫자와 함께 이 쪽에 남기고
  [등록부](../../validation/registered-not-met.md)에 올립니다. 결과를 본 뒤에 바꾼 것은 *사후*로 표시하며 판정을 바꾸지 않습니다.
- **시험.** 게이트는 `tests/galerkin/test_verification_*.py`에 있습니다. `--quick` 사다리를 더 넓은 허용 범위로 돌리며, 그 범위는 절마다 적었습니다.
- **기계.** 숫자는 Linux, Python 3.12, 스레드 하나로 계산했습니다. 시간은 그 기계의 값입니다.

## 열

### NAFEMS T2: 끝에서 복사하는 막대

길이 0.1 m 막대(k = 55.6 W/(m K))의 한쪽 끝이 1000 K입니다. 다른 끝은 방사율 0.98로 300 K 주위에 복사하고, 옆면은 단열입니다.
**Abaqus Benchmarks Guide 2016, 4.3.2가 인용한 NAFEMS 목표값 927 K와 비교합니다.**

`solve_steady_heat`에 `radiation`을 주면 요소 5, 10, 20개에서 모두 927.004 K입니다. 온도가 막대를 따라 선형이라 어느 메시에서나
값이 같고, 그 값은 끝면 열수지의 근입니다.

| 실행 전에 정한 기준 | 측정 | 판정 |
|---|---|---|
| T1-a: 927 K에서 0.5 K 이내 | 0.004 K | 충족 |
| T1-b: k (1000 − T)/L = ε σ (T⁴ − 300⁴)의 근에서 1e-6 K 이내 | 2e-12 K | 충족 |

시험은 전체를 돌립니다.

### NAFEMS T3: 끝 온도가 진동하는 막대

길이 0.1 m 막대(k = 35, ρ = 7200, c = 440.5)가 0 °C에서 시작합니다. 한쪽 끝은 0 °C에 머물고 다른 끝은 100 sin(π t/40) °C를 따릅니다.
**Abaqus Benchmarks Guide 2016, 4.3.3이 인용한 NAFEMS 목표값, 32초 뒤 0.08 m 지점의 36.60 °C와 비교합니다.**

| 요소 수 | 시간 간격 | 온도 | 36.60 °C와의 차이 | 정확한 급수해와의 차이 |
|---|---|---|---|---|
| 20 | 0.4 s | 36.5954 °C | −0.0046 K | −0.0078 K |
| 40 | 0.1 s | 36.6006 °C | +0.0006 K | −0.0025 K |
| 80 | 0.025 s | 36.6024 °C | +0.0024 K | −0.0007 K |

같은 문제의 급수해는 36.6031 °C이고, 반올림하면 공개된 값과 같습니다.

| 실행 전에 정한 기준 | 측정 | 판정 |
|---|---|---|
| T2-a: 0.2 K 이내 | 0.0024 K | 충족 |
| T2-b: 마지막 두 단계에서 메시 크기에 대한 차수 1.7 이상 | 급수해 대비 1.89 | 충족 |

기준에는 차수를 재는 방법이 적혀 있지 않았습니다. 급수해와 비교하면 1.62, 1.89입니다. 정확한 답 없이 세 값만으로 재면 1.50이라
범위를 벗어납니다. 첫 단계가 그 추정을 하기에는 아직 성깁니다. 시험은 전체를 돌리고 두 기준을 모두 확인합니다.

### NAFEMS 축대칭 과도: 표면을 가열한 원통

반지름 0.3 m, 높이 0.4 m인 강철 원통(k = 52, ρ = 7850, c = 460)이 0 °C에서 시작하고 표면이 갑자기 1000 °C가 됩니다.
**COMSOL 6.4 모델 문서 "Axisymmetric Transient Heat Transfer"가 인용한 NAFEMS 목표값, 190초 뒤 r = 0.1 m, z = 0.3 m의
186.5 °C와 비교합니다.**

| 요소 크기 | 시간 간격 | 온도 | 차이 |
|---|---|---|---|
| 20 mm | 4 s | 189.311 °C | +2.81 K |
| 10 mm | 1 s | 187.139 °C | +0.64 K |
| 5 mm | 0.25 s | 186.643 °C | +0.14 K |

| 실행 전에 정한 기준 | 측정 | 판정 |
|---|---|---|
| T3-a: 1.0 K 이내 | 0.14 K | 충족 |
| T3-b: 차수 1.5 이상 | 2.13, 외삽값 186.50 °C | 충족 |

`solve_transient_heat`는 시작할 때 절점마다 온도 하나를 요구하므로 표면 절점은 1000 °C에서 시작합니다. 시험은 앞의 두 크기를 돌리고
4 K까지 허용합니다. 가장 고운 크기는 약 40초 걸립니다. 일부러 같은 사각형을 평면 단면으로 풀면 182.9 °C가 나옵니다.

### NAFEMS 축대칭 정상: 일부 구간을 가열한 고리

r = 0.02–0.1 m, z = 0–0.14 m인 고리(k = 52 W/(m K))입니다. 안쪽 면의 z = 0.04–0.1 m 구간으로 5·10⁵ W/m²가 들어오고, 안쪽 면의
나머지는 단열, 다른 면은 0 °C입니다. **COMSOL 6.2 모델 문서 "Steady-State 2D Axisymmetric Heat Transfer with Conduction"이 인용한
NAFEMS 목표값, r = z = 0.04 m의 59.82 °C와 비교합니다.**

| 요소 크기 | 온도 | 차이 |
|---|---|---|
| 4 mm | 59.695 °C | −0.125 K |
| 2 mm | 59.789 °C | −0.031 K |
| 1 mm | 59.813 °C | −0.007 K |

| 실행 전에 정한 기준 | 측정 | 판정 |
|---|---|---|
| T4-a: 0.2 K 이내 | 0.007 K | 충족 |
| T4-b: 메시를 줄이면 변화가 줄어든다 | 0.094 K, 다음 0.024 K | 충족 |

시험은 전체를 돌립니다.
