# 공개된 문제를 문서로 풀기: 열, 유동, 소자, 골조

[English](../../../../../packages/simcase/published_problems.md) | **한국어**

[문서 홈](../../index.md)

아래 문서는 저마다 답이 공개되었거나 닫힌 식에서 나오는 문제 하나를 담고 있습니다. 돌려서 비교해 보고, 고쳐서 자기 모델로 쓰십시오. 파이썬 스크립트로 된
문제는 [검증 모음](../galerkin/verification_collection.md)에 더 있습니다.

```sh
simcase run examples/simcase/published_felix_brick.json -o brick          # 문서 하나
python examples/simcase/published_problems.py felix_brick                 # 풀고 공개된 값과 나란히 출력
python examples/simcase/published_problems.py felix_brick --fine          # 이 쪽의 고운 메시로 같은 일
```

이름을 주지 않으면 5분 안에 끝나는 것만 돌립니다. 문서는 성긴 메시로 들어 있고, `--fine`은 메시만 바꿉니다.

## 결과

허용 범위는 고운 메시를 두고 첫 실행 전에 정했습니다. 차이는 공개된 값에 대한 것입니다.

| 문서 (`published_….json`) | 종류 | 비교 대상 | 공개된 값 | 고운 메시 | 차이 | 허용 |
|---|---|---|---|---|---|---|
| `conjugate_channel` | `thermal.conjugate2d` | Lienhard와 Lienhard, *A Heat Transfer Textbook*, v6.00, 식 7.63 | Nu = 5.385 | 5.412 | +0.5 % | 1 % |
| `conjugate_square_duct` | `thermal.conjugate3d` | 같은 책, 표 7.4 | Nu = 3.608 | [아래](#충족하지-못한-것) | | 3 % |
| `square_cylinder_shedding` | `flow.transient_navier_stokes2d` | Sohankar, Norberg, Davidson의 **계산**, Int. J. Numer. Meth. Fluids 26 (1998), 표 IV | St 0.146, C_D 1.478, C_L의 rms 0.153 | 0.1470, 1.511, 0.190 | +0.7, +2.3 %; [마지막은 미충족](#충족하지-못한-것) | 3, 3, 10 % |
| `duct_startup` | `flow.transient_navier_stokes3d` | 닫힌 식, 이중 푸리에 급수 | 0.05, 0.1, 0.2초의 유량: 0.02273, 0.03052, 0.03450 | 0.02257, 0.03070, 0.03488 | −0.7, +0.6, +1.1 % | 2 % |
| 같은 문제 | | | 가운데 속도: 0.04314, 0.06226, 0.07209 | 0.04255, 0.06262, 0.07289 | −1.4, +0.6, +1.1 % | 2 % |
| `silicon_diode` | `semiconductor.steady2d` | Van Zeghbroeck, *Principles of Semiconductor Devices*, 예제 4.4, 이상 다이오드 식 | 40.7 µA | 39.96 | −1.8 % | 3 % |
| `felix_brick` | `em.transient_eddy3d` | TEAM 문제 4: Argonne 보고서 ANL/FPP/TM-224 그림 10의 **계산 결과 열세 개** | 11 ms에 최대 3.45 kA, 20 ms에 2.7 kA | 10.8 ms에 3.488 kA, 2.731 kA | +1.1 %, −0.2 ms, +1.2 % | 4 %, 1.5 ms, 4 % |
| `portal_frame`, 하중 넷 | `mechanics.frame3d` | Code_Aster V3.01.014 (SSLL14), 해석해 | 하중마다 값 다섯 | 네 자리까지 같음 | 최대 0.002 % | 0.1 % |
| `hinged_column` | `mechanics.frame_buckling3d` | Timoshenko (1956), Ansys Verification Manual VM127이 인용 | 38.553 lbf | 38.553 | −0.001 % | 0.1 % |
| `sway_frame` | `mechanics.frame_buckling3d` | 닫힌 식, k h tan(k h) = 6 | 199.20 kN | 198.97 | −0.1 % | 0.5 % |

## 충족하지 못한 것

| 실행 전에 정한 기준 | 측정 | 판정 | *사후* |
|---|---|---|---|
| M2: 정사각 덕트의 누셀트 수가 3.608의 3 % 이내 | 60 W/(m K)인 벽에서 4.198, +16.4 % | **등록, 미충족** | 15 W/(m K)에서 3.671, +1.7 % |
| M8: L자 뼈대의 좌굴 하중이 1.088 N(당김)과 0.680 N(밂)의 2 % 이내, Code_Aster V3.01.105 (SSLL105) | 당김은 "no positive load factor"로 거부, 밂은 1.648 N | **등록, 미충족** | |
| M3: 정사각 기둥 뒤에서 양력 계수의 rms가 0.153의 10 % 이내 | 0.190, +24 % | **등록, 미충족** | |

**덕트.** 처음 문서의 벽은 열을 너무 잘 전했습니다. 60 W/(m K)인 벽을 따라 열이 멀리 흘러 28 mm 길이 안에서 온도 분포가 자리 잡지 못하고, 비교하는
곳에서 물이 받는 열유속이 벽에 넣은 열보다 13 % 적습니다. 들어 있는 문서의 벽은 15 W/(m K)입니다. 이 소프트웨어 없이 따로 푼 단면의 값은 그 벽에서 3.583,
완전한 벽에서 3.6085입니다. 소프트웨어는 바꿀 것이 없습니다.

**L자 뼈대.** `mechanics.frame_buckling3d`는 굽힘 모멘트의 영향을 뺍니다. 그래서 옆으로 휘며 비틀리는 좌굴을 보지 못합니다
([다루는 범위](../galerkin/frame3d.md)). **이런 뼈대에서는 답이 훨씬 높게 나올 수 있습니다.** 여기서는 맞는 값이 0.68 N인데 경고 없이 1.65 N이 나왔습니다. 위의 두 뼈대처럼
부재가 축력을 받는 곳에 쓰십시오. 이 문서는 넣지 않았습니다. 빠진 항이 들어오면 이 문제를 다시 판정합니다.

**정사각 기둥 뒤의 양력.** 메시가 일부를 설명합니다. rms는 들어 있는 메시의 0.206에서 고운 메시의 0.190으로 줄었고 아직 줄어드는 중입니다. 나머지는 아직 설명하지 못합니다.
더 고운 메시와 더 짧은 시간 간격을 풀어 보고 있으며, 판정은 바뀌지 않습니다.

## 참고

- **`conjugate_channel`:** 두 판 사이의 물을 아래의 강판을 통해 데우고 위는 단열했으며, 입구에서 45 mm 되는 곳에서 비교합니다. 누셀트 수는 틈의 두
  배를 씁니다. 메시를 반으로 줄이면 0.005 % 바뀝니다. 나머지 차이는 열 입구 구간의 끝부분입니다.
- **`duct_startup`:** 덕트의 양 끝은 열려 있고 응력이 없습니다. 급수는 끝없는 덕트의 것입니다.
- **`silicon_diode`:** 식에는 800 µm 길이의 p쪽에서 생기는 전압 강하가 없습니다. 그래서 문서는 p쪽의 정공 이동도를 식에 없는 값인 10⁵ cm²/(V s)로 두었습니다.
  300 K의 kT/q로 같은 식을 계산하면 40.4 µA입니다. 책은 kT/q를 반올림했습니다.
- **`felix_brick`:** 구멍이 있는 알루미늄 벽돌이 11.9 ms로 줄어드는 0.1 T의 자기장 안에 있습니다. 문서는 정지 상태에서 1 − exp(−t/τ)로 시작하며, 부호만 반대인 같은 전류가
  나옵니다. 8분의 1을 긴 솔레노이드 안에서 풉니다. 공개된 값은 그림에서 대부분의 곡선이 모인 다발을 눈으로 읽은 것이라 0.05 kA쯤의 오차가 있습니다.
- **`portal_frame`:** 설명서 본문의 숫자 둘이 설명서 자신의 결과와 맞지 않습니다. 꼭대기의 힘은 2000 N이 아니라 20 000 N이고, 선하중은 서까래 1 m마다의 값입니다. 시험은
  네 하중을 모두 풉니다. 굽힘만 다루려고 단면적을 아주 크게 두었습니다.
- **`sway_frame`:** 부재가 모두 같고 기둥은 4 m입니다. 닫힌 식은 이 쪽을 위해 유도했고 전단과 줄어듦을 뺀 것입니다.
- **`square_cylinder_shedding`:** Re = 100. 원전에서는 유체가 옆면을 따라 미끄러지지만 문서로는 그렇게 쓸 수 없어 옆면이 흐름과 함께 움직입니다. 들어 있는 그대로 20분 걸립니다.

출처가 다른 문헌을 인용한 경우 우리가 읽은 것은 인용한 쪽뿐입니다. 표나 그림은 옮기지 않았습니다. `tests/simcase/test_published_problems.py`는 들어 있는 그대로의 문서를 돌리며,
`duct_startup`과 `square_cylinder_shedding`에는 `slow` 표시가 있습니다.
