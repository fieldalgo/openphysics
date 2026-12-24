# Added

## English

- `simcase`: **a warning when `top` or `bottom` of a stack of layers may be meant as its upper or lower face (`W-TOP-IS-A-SIDE`).** The layers are stacked along z, so those names are sides along y and the faces are `z1` and `z0`; a load given to `top` went to a side without a word. The answer does not change; `accept` on the component acknowledges the warning, and until then `simcase run --strict` ends with 3. [Mesh routes](docs/packages/simcase/thermal_steady3d.md#mesh-routes).

## 한국어

- `simcase`: **쌓은 층의 `top`이나 `bottom`을 윗면이나 아랫면으로 뜻했을 수 있을 때 경고합니다(`W-TOP-IS-A-SIDE`).** 층은 z로 쌓이므로 그 이름은 y 방향의 옆면이고 윗면과 아랫면은 `z1`과 `z0`입니다. `top`에 준 하중은 말없이 옆면에 걸렸습니다. 답은 바뀌지 않으며, 구성 요소의 `accept`로 인정할 수 있습니다. 인정하기 전에는 `simcase run --strict`가 3으로 끝납니다. [메시 경로](packages/simcase/thermal_steady3d.md#메시-경로).
