# Changed

## English

- `simcase`: `joule.steady3d` reports `I-NO-CURRENT` at `physics.<n>.prescribed_electric_potential` when every fixed potential is equal (`Every fixed potential is 1 V: no current flows and nothing is heated.`). The run solves as before, with no current, no Joule heat and no `resistance`; `joule.transient3d` takes such a document the same way, so a voltage sweep through zero runs. [Steady Joule heating in 3D](docs/packages/simcase/joule_steady3d.md#keys).

## 한국어

- `simcase`: `joule.steady3d`는 고정 전위가 모두 같으면 `physics.<n>.prescribed_electric_potential`에서 `I-NO-CURRENT`를 알립니다(`Every fixed potential is 1 V: no current flows and nothing is heated.`). 실행은 지금처럼 전류도 Joule 열도 `resistance`도 없이 풉니다. `joule.transient3d`도 같은 문서를 똑같이 받으므로 0을 지나는 전압 훑기도 실행됩니다. [3D 정상 Joule 가열](packages/simcase/joule_steady3d.md#키).
