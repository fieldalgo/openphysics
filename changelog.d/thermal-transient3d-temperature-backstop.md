# Fixed

## English

- `simcase`: **`thermal.transient3d` refuses a result with a temperature that is not finite or not above 0 K.** A bar insulated but for a heat flux, solved in one backward-Euler interval of 1e15 s (about 5e13 times its storage time), came back near -3.8e15 K without a refusal (with OpenBLAS's Haswell kernel, near +6.0e16 K). Before a result is returned, `simcase.transient_checks.check_transient_result` now refuses a solved temperature that is not finite (`E-CONTRACT` at `physics.<name>`), then one at or below 0 K (`E-TEMPERATURE-NONPOSITIVE` at `physics.<name>`, which the registry held but nothing checked), naming the value, the time and the node position and saying what to change. Every result above 0 K is returned unchanged. The page states how many digits a long interval loses when no heat sink holds the level. [Transient 3D heat](docs/packages/simcase/thermal_transient3d.md#limitations).

## 한국어

- `simcase`: **`thermal.transient3d`가 유한하지 않거나 0 K를 넘지 않는 온도가 있는 결과를 거부합니다.** 열유속 말고는 단열한 막대를 후진 오일러 구간 하나 1e15 s(저장 시간의 약 5e13배)로 풀면 거부 없이 약 -3.8e15 K가 나왔습니다(OpenBLAS의 Haswell 커널에서는 약 +6.0e16 K). 이제 결과를 돌려주기 전에 `simcase.transient_checks.check_transient_result`가 유한하지 않은 풀이 온도(`physics.<name>`의 `E-CONTRACT`)를, 이어서 0 K 이하의 온도(`physics.<name>`의 `E-TEMPERATURE-NONPOSITIVE`. 등록부에 있었지만 아무것도 검사하지 않던 코드)를 거부하며, 값과 시각과 절점 위치를 적고 무엇을 바꿀지 말합니다. 0 K를 넘는 결과는 모두 그대로 돌려줍니다. 열을 빼내는 곳이 없을 때 긴 구간이 잃는 자릿수를 쪽에 적었습니다. [과도 3D 열](packages/simcase/thermal_transient3d.md#제한-사항).
