# Changed

## English

- `galerkin`, `simcase`: the 2D St. Venant–Kirchhoff solid of the fluid–structure solvers builds its tangent in closed form instead of by twelve complex-step residuals. A run of the solid alone takes a third of the time (100 steps of a bar of 304 triangles: 14.4 to 4.5 s of processor time on a busy machine). Answers change by rounding. [Fluid–structure interaction](docs/packages/galerkin/fsi.md).

## 한국어

- `galerkin`, `simcase`: 유체–구조 풀이의 2D St. Venant–Kirchhoff 고체가 접선을 복소 단계 잔차 열두 번 대신 닫힌 식으로 만듭니다. 고체만 푸는 실행은 3분의 1의 시간에 끝납니다(삼각형 304개 막대의 100걸음: 붐비는 기계에서 프로세서 시간 14.4초에서 4.5초). 답은 반올림만큼 달라집니다. [유체–구조 연성](packages/galerkin/fsi.md).
