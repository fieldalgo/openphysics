# Changed

## English

- `galerkin`, `simcase`: **3D steady electric conduction factors its symmetric system as symmetric.** A `joule.steady3d` document of 73,955 nodes takes 20 to 22 s instead of 116 to 136 s, at half the peak memory (1.1 instead of 2.3 GiB). Conductivity models, transient runs and coupled runs gain it in every pass. Potentials and currents change in their last digits. [Details](docs/packages/galerkin/electric_steady3d.md).

## 한국어

- `galerkin`, `simcase`: **3D 정상 전기 전도가 대칭인 계를 대칭으로 분해합니다.** 절점 73,955개인 `joule.steady3d` 문서가 116-136초에서 20-22초로 줄고, 최대 메모리는 절반입니다(2.3 → 1.1 GiB). 전도율 모델, 과도 실행, 결합 실행은 매 반복에서 이득을 봅니다. 전위와 전류는 마지막 자리에서 달라집니다. [자세히](packages/galerkin/electric_steady3d.md).
