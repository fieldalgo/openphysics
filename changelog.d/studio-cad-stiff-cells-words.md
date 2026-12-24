# Added

## English

- `simcase`: **Studio says when a first-order structural result is too stiff on its mesh (v16 section 20).** A record with `stiff_cells` shows, above the Bodies table and next to the largest displacements: for given loads, that the result bends too little and the part really bends about 1 / ratio times as far (an estimate), with *(bends too little)* beside the listed bodies' displacement; for a temperature or prescribed displacement, only that the elements are too stiff and stresses and displacements may be off. Both advise second-order elements or a finer mesh, and **Solve at second order** sets the study in one step. Without the key nothing is said, which is no proof of accuracy. [Workspace guide](docs/packages/simcase/workspace.md).

## 한국어

- `simcase`: **Studio가 1차 구조 결과가 메시에서 너무 뻣뻣하면 알립니다(버전 16 20절).** `stiff_cells`가 있는 기록은 바디 표 위, 최대 변위 옆에 알립니다. 주어진 하중이면 결과가 덜 휘고 부품이 실제로 약 1/비 배만큼 휜다고(추정) 적고 그 바디의 변위에 *(덜 휨)*을 붙입니다. 온도나 처방 변위면 요소가 너무 뻣뻣해 응력과 변위가 틀릴 수 있다고만 적습니다. 둘 다 2차 요소나 더 촘촘한 메시를 권하고, **2차로 풀기**가 스터디를 한 번에 바꿉니다. 키가 없으면 아무것도 말하지 않으며, 그것이 정확하다는 뜻은 아닙니다. [작업 공간 안내](packages/simcase/workspace.md).
