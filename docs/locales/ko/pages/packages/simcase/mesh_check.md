# 메시가 충분히 고운가? 열과 탄성 직사각형 문서(`results.mesh_check`)

[English](../../../../../packages/simcase/mesh_check.md) | **한국어**

[문서 홈](../../index.md)

`"results": {"mesh_check": true}`는 문서를 다른 격자에서 한 번 더 풀어 온도나 변위가 얼마나 **달라졌는지** 알려 줍니다. 기본값은
꺼짐입니다. `mesh.subdivision_count`를 쓰는 직사각형의 세 문서 형식이 받습니다: `thermal.steady2d`, `mechanics.elasticity2d`,
`mechanics.thermoelastic2d`. 판과 쉘은 [따로 설명합니다](mechanics_shell.md#메시가-충분히-고운가).

```json
"results": {"mesh_check": true}
```

> between 16 x 16 and 32 x 32 cells the displacement changed by 5.9 % of its largest value after the closest rigid motion is taken
> out, and by 2.04 % with it left in (the 5 % limit is for the largest change): the 16 x 16 grid is not shown to be right, and the
> change is mostly its own error; stresses are not judged; next, try mesh.subdivision_count [32, 32] (its solve took under 1 s here)

- **두 번째 격자**는 삼각형 200,000개까지 각 방향 두 배의 칸을 씁니다. 그래서 변화의 대부분은 문서 자신의 격자의 오차입니다. 더 큰
  문서는 절반의 칸과 비교하며, 이때 변화의 대부분은 절반 격자의 오차입니다. 두 칸 수가 짝수이고, 변마다 2칸 이상 남고,
  [변의 균열](mechanics2d.md)이 절반 격자 위에 있어야 합니다. 둘 다 안 되면 문서를 `results.mesh_check`에서 거부합니다.
- **결과는 바뀌지 않습니다.** 문서 자신의 격자에서 푼 결과이며 비트까지 같습니다.
- **온도**: 두 격자가 공유하는 꼭짓점에서의 최대 변화를 문제의 온도 범위로 나눈 값입니다. 범위는 해, 지정 온도, 열을 주고받는
  주위 온도 가운데 가장 낮은 것부터 가장 높은 것까지입니다. 켈빈 값 자체로 나누지 않습니다.
- **변위**: 최대 변화를 최대 변위로 나눈 값이며, 가장 가까운 강체 운동을 뺀 것과 넣은 것 두 가지입니다. 한도는 둘 중 큰 값에
  씁니다.

| `verdict` | 언제 | 뜻 |
|---|---|---|
| `speaks_for_temperature`, `speaks_for_displacement`, `speaks_for_temperature_and_displacement` | 모든 변화가 5 % 이하 | 문서 격자의 이 장들을 뒷받침하며, 다른 것은 뒷받침하지 않음 |
| `not_shown` | 어떤 변화가 5 % 초과 15 % 이하 | 격자가 *옳다고 확인되지 않음*, `W-MESH-CHANGE` |
| `too_coarse` | 어떤 변화가 15 % 초과 | 같은 경고. 격자가 너무 성겨 판단할 수 없음: 더 곱게 하고 다시 검사 |
| `rounding` | 장이 하중이나 온도에 견주어 반올림 오차임 | 비교할 것이 없음. 예: 어디나 같은 온도. 경고 없음 |

- **응력과 열유속은 판정하지 않습니다.** 고정한 변이 직사각형의 모서리에서 끝나는 곳이나 균열 끝에서는 정확한 응력이나 열유속에
  상한이 없을 수 있고, 그러면 격자를 곱게 할수록 수가 커집니다. 변위가 자리 잡았다는 사실은 이에 대해 아무것도 말하지 않습니다.
- **알려 주지만 판정하지 않는 것**(`not_judged`): 고정한 변의 열량 합과 반력 합의 변화, 변의 균열의 고리마다 J, K_I, K_II의 변화.
  고정한 변이 하나면 합은 하중이 정하므로 메시에 대해 아무것도 말하지 않으며, 그렇다고 적습니다.
- **변화량은 오차가 아닙니다.** 느리게 자리 잡는 해에서는 더 작습니다. 고정한 면과 단열한 면이 270°로 만나는 경우에 변화는
  4.1 %, 오차는 10.8 %였습니다.
- **비용:** 두 배의 칸이면 실행 시간은 5–7배, 메모리는 최대 3.6배입니다(삼각형 50,000개: 열 0.9 → 4.5초, 탄성 2.6 → 18초와
  0.4 → 1.3 GB). 절반의 칸이면 4분의 1쯤 더합니다.
- **받지 않는 것**(이름을 밝혀 거부): 영역 문서(`mesh.element_size`), 다른 모든 문서 형식, Studio의 열 화면.

## 요약

`mesh_check`에는 `checked`, `cells`, `second_cells`, `second_grid`(`"twice"` 또는 `"half"`이며 뒤의 것은 `reason`과 함께),
`verdict`, `temperature_range`(K), `temperature_change`, `displacement_change`, `displacement_change_with_rigid_motion`(비율),
`change_limit`(0.05), `too_coarse_limit`(0.15), `not_judged`, `statement`, `solve_seconds`가 있고, 한도를 넘으면 `next_step`이
있습니다. 다음 `cells`와 여기서 걸린 `seconds`, 또는 넘어선 `triangle_limit`입니다. 변위가 반올림 오차이면 변화량 대신
`largest_displacement`(m)가 있습니다.

## 검증

기준과 경우와 한도는 코드보다 먼저 등록했습니다(2026-12-23). 오차 e는 문서 격자의 정확한 장에 대한 오차이며 변화와 같은 방식으로
잽니다. 격자와 그 세분의 104쌍입니다: 열·탄성·열탄성의 사인 장, 복합 원통, 높이의 20배까지 긴 끝 전단 외팔보(ν = 0.49와
0.499도)(56쌍), 그리고 90°–315° 모서리와 개재물의 특이 장 r^L(48쌍. 직사각형에는 없으며 느린 수렴을 시험합니다).

| | 기준 | 결과 |
|---|---|---|
| G1 | e > 15 %인 쌍의 95 % 이상이 5 % 넘게 변함, e > 30 %는 모두 | 27 중 27, 23 중 23 |
| G2 | e < 5 %인 쌍 가운데 5 % 넘게 변하는 것은 10 % 이하 | 59 중 0 |
| G3 | 변화가 5 % 이하인 쌍에 e > 15 %가 없고 95 % 이상이 e < 10 % | 없음, 73 중 71, 가장 큰 e 11.3 % |
| G7 | 모서리 지수를 그 자신의 닫힌 방정식과 비교 | 1e-10 안 |
| G8, G9 | 변형의 1000배인 강체 운동, 어디나 1000 K 높임, 크기의 1000배만큼 옮긴 직사각형: 변화가 1e-6 안에서 같음. m 대신 mm: 비트까지 같음 | 충족 |
| G10 | 이 형식의 배포 예제 열 개의 배열을 이전 버전과 SHA-256으로 비교(검사를 켠 것과 끈 것), 검사 없는 요약도 비교 | 같음 |
| G11 | 보고한 변화를 따로 실행한 두 문서의 변화와 비교 | 1e-12 안 |
| G13, G14 | 두 번째 격자의 선택과 거부, 다른 문서 형식은 키를 거부 | 충족 |

변위 오차를 강체 운동을 넣은 채 재면, 오차가 1.5–2.0 %인 외팔보 셋이 7 % 변합니다. 충분히 고운 격자에도 경고가 나올 수 있으며
문구는 이를 허용합니다. e < 5 %인 쌍 가운데 15 % 넘게 변한 것은 없습니다.

시험: `tests/simcase/test_rectangle_mesh_check.py`, 약 15초. 경우는 `rectangle_mesh_check_cases.py`에 있습니다.
