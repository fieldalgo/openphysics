# Fixed

## English

- `simcase`: **`joule.steady3d` and `thermal.transient3d` report `I-THIN-LAYER` on the extrude route.** They forwarded only a `build_mesh3d` result's diagnostics, so a layer stack meshed by meshine.extrude (three slab layers at 0.8 mm, a 0.5 mm core with about one element through it) reported nothing, while `thermal.steady3d` reported the core. All three kinds now take their mesh diagnostics from one function, `thermal3d.mesh_diagnostics`; the other diagnostics are unchanged. [Transient 3D heat](docs/packages/simcase/thermal_transient3d.md#keys), [steady 3D Joule heating](docs/packages/simcase/joule_steady3d.md).

## 한국어

- `simcase`: **`joule.steady3d`와 `thermal.transient3d`가 extrude 경로에서 `I-THIN-LAYER`를 알립니다.** 두 종류는 `build_mesh3d` 결과의 진단만 넘겨서, meshine.extrude로 메시한 층 쌓기(0.8 mm의 슬래브 층 세 개, 두께 방향 요소가 하나쯤인 0.5 mm 코어)에서 아무것도 알리지 않았고, `thermal.steady3d`는 코어를 알렸습니다. 이제 세 종류 모두 한 함수 `thermal3d.mesh_diagnostics`에서 메시 진단을 받습니다. 다른 진단은 바뀌지 않습니다. [과도 3D 열](packages/simcase/thermal_transient3d.md#키), [정상 3D Joule 가열](packages/simcase/joule_steady3d.md).
