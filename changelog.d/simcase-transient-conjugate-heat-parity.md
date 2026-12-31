# Fixed

## English

- `simcase`: **a transient conjugate heat inlet is judged on both parts of the heat it conducts, as in the steady kind.** An inlet whose temperature holds a solid as well was judged on its solid part only, so an inlet heated through the fluid, 7.6 % to 30 % too cold against the same channel behind an unheated duct, was silent. Both parts are now judged as in `thermal.conjugate2d`: 1 % into the solid, 5 % through the fluid. The temperatures are unchanged. [Transient conjugate heat documents](docs/packages/simcase/transient_conjugate_heat.md#warnings).

## 한국어

- `simcase`: **과도 공액 열전달 입구를 정상 종류처럼 전도하는 열의 두 몫으로 판정합니다.** 입구 온도가 고체도 잡으면 고체 몫만 판정해서, 가열 없는 덕트 뒤의 같은 채널보다 7.6~30 % 차갑게 나온 유체 쪽 가열 입구가 조용했습니다. 이제 `thermal.conjugate2d`처럼 두 몫을 판정합니다: 고체로 1 %, 유체를 지나 5 %. 온도는 그대로입니다. [과도 공액 열전달 문서](packages/simcase/transient_conjugate_heat.md#경고).
