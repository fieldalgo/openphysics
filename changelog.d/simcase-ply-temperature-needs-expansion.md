# Fixed

## English

- `simcase`: **a temperature on a layered `mechanics.plate2d` or `mechanics.shell3d` whose ply gives no `linear_expansion_coefficient` is refused.** The temperature did nothing on that ply, and the run said nothing about it. The refusal names the material. Write 0 for a ply that does not expand. A temperature load of 0 is taken as before. [Plates and shells](docs/packages/simcase/mechanics_shell.md).

## 한국어

- `simcase`: **층으로 된 `mechanics.plate2d`나 `mechanics.shell3d`에서 `linear_expansion_coefficient`가 없는 층에 온도를 주면 거부합니다.** 전에는 그 층에서 온도가 아무 일도 하지 않았고 실행도 알리지 않았습니다. 거부 문장이 재료의 이름을 댑니다. 팽창하지 않는 층에는 0을 적으십시오. 0인 온도 하중은 전처럼 받습니다. [판과 쉘](packages/simcase/mechanics_shell.md).
