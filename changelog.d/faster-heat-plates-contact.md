## English

- `galerkin`, `simcase`: **more solves take a half to a fifth of their time.** The answers change by rounding at most.
  - `solve_conjugate_heat_3d` assembles its elements by matrix products and factors large meshes by nested dissection (23,751 unknowns: 5.8 s to 0.7 s for the factor); `solve_conjugate_heat` assembles in the same way. Answers agree to 3e-13.
  - `solve_steady_electric_3d`, and the transient Joule heating built on it, and the plates of `mindlin_plate` and `laminated_plate` factor their stiffness as the positive definite matrix it is (15,625 nodes: 2.4 s to 1.0 s; 68,485 plate unknowns: 11.1 s to 2.5 s).
  - A linear `solve_transient_heat` with equal steps factors once instead of at every step. 2D contact, 2D enclosure view factors, explicit dynamics and the transient acoustic solve are faster too. These keep their bits.
  - `simcase` makes the table that checks a document's entries once per kind, not at every document.

## 한국어

- `galerkin`, `simcase`: **더 많은 풀이의 시간이 절반에서 5분의 1로 줄었습니다.** 답은 많아야 반올림만큼 바뀝니다.
  - `solve_conjugate_heat_3d`는 요소를 행렬 곱으로 조립하고 큰 메시를 중첩 분할로 분해합니다(미지수 23,751개의 분해: 5.8초에서 0.7초). `solve_conjugate_heat`도 같은 방법으로 조립합니다. 답은 3e-13 안에서 같습니다.
  - `solve_steady_electric_3d`와 이를 쓰는 과도 줄 발열, 그리고 `mindlin_plate`와 `laminated_plate`의 판은 강성을 양의 정부호 행렬로 분해합니다(절점 15,625개: 2.4초에서 1.0초, 판의 미지수 68,485개: 11.1초에서 2.5초).
  - 시간 간격이 같은 선형 `solve_transient_heat`는 걸음마다가 아니라 한 번만 분해합니다. 2D 접촉, 2D 밀폐 공간의 형상 계수, 양해법 동역학, 과도 음향 풀이도 빨라졌습니다. 이들은 비트까지 그대로입니다.
  - `simcase`는 문서의 항목을 확인하는 표를 문서마다가 아니라 종류마다 한 번 만듭니다.
