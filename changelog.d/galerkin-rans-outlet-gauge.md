# Fixed

## English

- `galerkin`: **a RANS outlet held only tangentially no longer loses mass.** An outlet held only tangentially, `(None, 0.0)` on x = const, fixes the pressure through its normal stress, but `solve_rans_spalart_allmaras_2d` added a mean-zero pressure gauge as if the domain were enclosed, and its multiplier removed mass without a warning: a laminar channel carried 1.0 in and −0.15 out, with wall shear 0.106 for Poiseuille's 0.3. The gauge is now added only when no edge is natural and no edge leaves a component with a part along its normal free; the channel keeps its mass and Poiseuille's shear to 1e-6, the same as with a natural outlet. A free tangential component (a symmetry line) still leaves the gauge. [2D RANS](docs/packages/galerkin/rans.md).

## 한국어

- `galerkin`: **접선만 고정한 RANS 출구에서 질량이 더는 사라지지 않습니다.** 접선만 고정한 출구(x = 상수에서 `(None, 0.0)`)는 법선 응력으로 압력을 정합니다. 그런데도 `solve_rans_spalart_allmaras_2d`는 닫힌 영역처럼 평균 0 압력 기준을 더했고, 그 승수가 경고 없이 질량을 없앴습니다. 층류 수로에서 들어온 1.0이 −0.15로 나갔고, 벽 전단은 Poiseuille의 0.3 대신 0.106이었습니다. 이제 자연 변이 없고 법선 방향 성분을 가진 성분을 비워 두는 변도 없을 때만 기준을 더합니다. 수로는 자연 출구일 때와 같이 질량과 Poiseuille 전단을 1e-6 안으로 지킵니다. 접선 성분만 비운 변(대칭선)은 여전히 기준을 남깁니다. [2D RANS](packages/galerkin/rans.md).
