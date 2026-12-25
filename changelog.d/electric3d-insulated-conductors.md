# Fixed

## English

- `galerkin`, `simcase`: **3D steady electric conduction gets the field right around conductors inside insulators.** Where a conductor lies in an insulator that itself lies beside a conductor carrying current, the potential of the inner one was lost to rounding from a conductivity ratio of about 1e8 on, and the field in the insulator could be wrong by any factor without a word. Such conductors are now checked one by one and their potentials solved for. Of 8,600 random problems with ratios up to 1e17, 386 had a field wrong by more than 1e-6 and 278 were refused; now one field is, and none is refused. A loose conductor is solved at every ratio. These solves take 2.5 to 10 times as long; the others keep their bits. The 3D Joule heating documents use the same solve. [Details](docs/packages/galerkin/electric_steady3d.md#conductors-that-no-terminal-touches).

## 한국어

- `galerkin`, `simcase`: **3D 정상 전기 전도가 절연체 속 도체 둘레의 전기장을 바르게 구합니다.** 전류를 나르는 도체 옆의 절연체 속에 다른 도체가 있으면, 전도율 비 약 1e8부터 안쪽 도체의 전위가 반올림에 묻혀 절연체의 전기장이 아무 말 없이 몇 배로든 틀릴 수 있었습니다. 이제 그런 도체를 하나씩 검사하고 전위를 따로 구합니다. 비가 1e17까지인 무작위 문제 8,600개 가운데 전에는 386개의 전기장이 1e-6 넘게 틀리고 278개를 거부했지만, 이제 틀린 것은 1개이고 거부하는 것은 없습니다. 단자가 닿지 않는 도체는 어떤 비에서도 풉니다. 이런 풀이는 시간이 2.5-10배 들고, 나머지는 비트까지 그대로입니다. 3D 줄 발열 문서도 같은 풀이를 씁니다. [자세히](packages/galerkin/electric_steady3d.md#단자가-닿지-않는-도체).
