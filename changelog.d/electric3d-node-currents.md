# Fixed

## English

- `galerkin`, `simcase`: **3D steady electric conduction gets the current density inside a good conductor right.** Next to a much poorer medium it could be lost to rounding without a word, by a factor of 4 in the worst of 1,998 random boxes with conductivity ratios up to 1e14 and by up to 200 in layers in series, while the terminal currents and the power were right. The net current at the nodes is now checked, and a solution that fails is corrected from its potential differences. The correction itself is more exact, and solves some problems that were refused. Solutions that pass keep their bits. The 3D steady and transient Joule heating documents use the same solve. [Details](docs/packages/galerkin/electric_steady3d.md#conductors-that-no-terminal-touches).

## 한국어

- `galerkin`, `simcase`: **3D 정상 전기 전도가 좋은 도체 안의 전류 밀도를 바르게 구합니다.** 훨씬 나쁜 매질 옆에서는 이 값이 아무 말 없이 반올림에 묻힐 수 있었습니다. 전도율 비가 1e14까지인 무작위 상자 1,998개 가운데 가장 나쁜 것은 4배, 직렬 층에서는 200배까지 틀렸고, 그때도 단자 전류와 전력은 맞았습니다. 이제 절점의 알짜 전류를 검사하고, 통과하지 못한 해는 전위차로 보정합니다. 보정도 더 정확해져서 거부하던 문제 일부를 풉니다. 통과한 해는 비트까지 그대로입니다. 3D 정상·과도 줄 발열 문서도 같은 풀이를 씁니다. [자세히](packages/galerkin/electric_steady3d.md#단자가-닿지-않는-도체).
