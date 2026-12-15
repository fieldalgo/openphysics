# Added

## English

- `galerkin`: **`galerkin.mindlin_plate.solve_mindlin_plate`, Reissner–Mindlin plate bending without shear locking.** A Durán–Liberman type triangle (P2 rotation, P1 deflection, shear through the lowest-order Nédélec projection) on a mid-surface mesh; clamped, hard and soft simple supports and prescribed edges; pressure and point forces; deflection, rotation, moments, shear forces and reactions. Validated against exact Mindlin fields of square and circular plates for span/thickness from 10 to 10,000 (no locking), Navier series and stored scikit-fem Morley values; rounding in the shear force and the reaction balance of very thin plates misses three registered bounds, as stated in the limits. [Reissner–Mindlin plates](docs/packages/galerkin/mindlin_plate.md).

## 한국어

- `galerkin`: **전단 잠김 없는 Reissner–Mindlin 판 굽힘 `galerkin.mindlin_plate.solve_mindlin_plate`.** 중립면 메시 위 Durán–Liberman 형 삼각형(P2 회전, P1 처짐, 최저차 Nédélec 투영을 거친 전단); clamped, hard·soft 단순지지와 지정 변; 압력과 집중하중; 처짐·회전·모멘트·전단력·반력. 폭/두께 10–10,000의 정사각·원판 정확 Mindlin 장(잠김 없음), Navier 급수, 저장한 scikit-fem Morley 값으로 검증했고, 아주 얇은 판의 전단력과 반력 합의 반올림이 등록한 한계 셋에 못 미치는 것은 한계 절에 적었습니다. [Reissner–Mindlin 판](packages/galerkin/mindlin_plate.md).
