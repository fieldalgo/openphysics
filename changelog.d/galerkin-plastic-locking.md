# Fixed

## English

- `galerkin`, `simcase`: **plasticity on linear tetrahedra says when the mesh locks.** A steel pad between rough platens came out with 68 % too much force and no warning, because locking keeps the plastic strain below the old limit; `mechanics.plasticity3d`, whose default is linear tetrahedra, had no warning at all. Both plasticity types now report `W-P1-LOCKING` from the new `galerkin.plastic_locking.estimate_plastic_locking`, and `mechanics.plasticity3d` takes `accept`. The figure is often too mild. The old rule of 10 yield strains no longer fires on a uniform state, such as a bar pulled between rollers. No result changes; it adds 6 to 30 % to the solve. [Method and limits](docs/packages/galerkin/plastic_locking.md).
- `simcase`: `simcase run --strict` also exits 3 for an unacknowledged `W-SMALL-STRAIN` or `W-FEW-TIME-STEPS`, which come after the solve.

## 한국어

- `galerkin`, `simcase`: **선형 사면체의 소성 풀이가 메시가 잠기면 알립니다.** 거친 판 사이의 강철 패드가 힘이 68 % 큰데도 경고가 없었습니다. 잠기면 소성 변형률이 예전 한계보다 작게 묶이기 때문입니다. 선형 사면체가 기본인 `mechanics.plasticity3d`에는 경고가 아예 없었습니다. 이제 두 소성 형식이 새 `galerkin.plastic_locking.estimate_plastic_locking`으로 `W-P1-LOCKING`을 내고, `mechanics.plasticity3d`도 `accept`를 받습니다. 수치는 너무 약할 때가 많습니다. 항복 변형률 10배라는 예전 규칙은 롤러 사이에서 당긴 막대처럼 고른 상태에서는 더 나지 않습니다. 결과는 바뀌지 않으며, 풀이 시간이 6~30 % 늘어납니다. [방법과 한계](packages/galerkin/plastic_locking.md).
- `simcase`: `simcase run --strict`는 풀이 뒤에 나는 `W-SMALL-STRAIN`과 `W-FEW-TIME-STEPS`를 인정하지 않은 경우에도 3으로 끝납니다.
