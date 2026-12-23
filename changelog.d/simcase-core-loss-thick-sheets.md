# Changed

## English

- `simcase`: the `bertotti` law of the `core_loss` block warns with `W-LAMINATION-THICK` when the sheets are thicker than the skin depth, and says by how much the classical part is then too large; so does a sheet thicker than its region is wide. No loss value changes. A core region that conducts is told once what to do. The log and the summary give the largest flux density in the core and say that it does not saturate; the induction heating documents say that nothing melts. [Core loss](docs/packages/simcase/em_eddy_current2d.md#core-loss).
- `physmat`: core-loss densities can be written in `kW/m^3`; the refusals of `W/kg`, `W/g`, `mW/g`, `kW/kg` and `W/lb` say to multiply by the mass density; diagnostic code `W-LAMINATION-THICK`.

## 한국어

- `simcase`: `core_loss` 블록의 `bertotti` 법칙은 강판이 표피 깊이보다 두꺼우면 `W-LAMINATION-THICK`으로 경고하고, 그때 고전 성분이 얼마나 큰지 알립니다. 영역의 폭보다 두꺼운 강판도 경고합니다. 손실 값은 바뀌지 않습니다. 전기가 통하는 철심에는 할 일을 한 번에 말합니다. 로그와 요약에 철심의 가장 큰 자속 밀도와 포화하지 않는다는 말을 적고, 유도 가열 문서는 녹지 않는다고 알립니다. [철손](packages/simcase/em_eddy_current2d.md#철손).
- `physmat`: 철손 밀도를 `kW/m^3`로 적을 수 있습니다. `W/kg`, `W/g`, `mW/g`, `kW/kg`, `W/lb`의 거부는 질량 밀도를 곱하라고 말합니다. 진단 코드 `W-LAMINATION-THICK`을 더했습니다.
