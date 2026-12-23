# Added

## English

- `galerkin`, `simcase`: **linear mechanics documents say when their own result breaks the theory.** A cantilever deflecting by 95 % of its length was solved in silence. Static 2D and 3D, frame, plate, shell and `mechanics.transient3d` documents now report `W-SMALL-STRAIN` above a rotation of 0.3 rad or a strain of 5 %, and plates above a deflection of half their thickness. `mechanics.elasticity2d` and `mechanics.elasticity3d` also report a body that stretches, softens or snaps through as it deflects, such as a thin strip clamped at both ends (32 % too much deflection at 0.93 thicknesses), from the new `galerkin.large_deflection.estimate_large_deflection`, which can cost a second linear solve. Shells and thermal stress are still silent there. [Limits](docs/packages/simcase/mechanics_elasticity3d.md#small-strain-theory).
- `galerkin`, `simcase`: **structural transients say when the time steps are too long.** `solve_structural_transient_3d` raises `FewStepsWarning`, and `mechanics.transient3d` reports `W-FEW-TIME-STEPS`, when the motion has fewer than 10 steps per period, read from the solution; the period comes out 12 % long at 5 steps. No result changes. [Details](docs/packages/galerkin/structural_transient3d.md#too-few-time-steps).

## 한국어

- `galerkin`, `simcase`: **선형 역학 문서가 자기 결과가 이론을 벗어나면 알립니다.** 처짐이 길이의 95 %인 외팔보도 말없이 풀렸습니다. 이제 2D·3D 정적, 골조, 판, 쉘, `mechanics.transient3d` 문서는 회전이 0.3 rad나 변형률이 5 %를 넘으면, 판은 처짐이 두께의 절반을 넘어도 `W-SMALL-STRAIN`을 냅니다. `mechanics.elasticity2d`와 `mechanics.elasticity3d`는 양 끝을 고정한 얇은 띠(두께의 0.93배 처짐에서 32 % 큼)처럼 처지면서 늘어나거나 물러지거나 뒤집히는 물체도 새 `galerkin.large_deflection.estimate_large_deflection`로 알립니다. 선형 풀이가 한 번 더 들 수 있습니다. 쉘과 열응력은 여전히 말이 없습니다. [한계](packages/simcase/mechanics_elasticity3d.md#작은-변형률-이론).
- `galerkin`, `simcase`: **구조 과도 해석이 시간 단계가 너무 길면 알립니다.** 해에서 읽은 운동의 한 주기에 단계가 10개보다 적으면 `solve_structural_transient_3d`는 `FewStepsWarning`을, `mechanics.transient3d`는 `W-FEW-TIME-STEPS`를 냅니다. 5단계면 주기가 12 % 길게 나옵니다. 결과는 바뀌지 않습니다. [설명](packages/galerkin/structural_transient3d.md#시간-단계가-모자랄-때).
