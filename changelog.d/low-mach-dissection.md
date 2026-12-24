# Changed

## English

- `galerkin`: **Low-Mach buoyant flows factor several times faster and in a third of the memory.** `solve_low_mach_buoyant_flow` now factors its larger systems as the Boussinesq solver does, in one nested-dissection order made once per solve, with the thermodynamic pressures last. The cavity at Ra 1e6 on 64 × 64 (about 54,000 unknowns) takes 101 s instead of 334 s and 0.75 GB instead of 2.1 GB. The Newton iterations and gravity steps are the same, and the fields and Nusselt numbers move by less than 1e-14 of their size. Smaller systems keep the previous factor and the same bits. `factor_fill` reports the new factor: 6.9 instead of 19.6 there. [Low-Mach buoyant flow](docs/packages/galerkin/low_mach_buoyant_flow.md).

## 한국어

- `galerkin`: **저마하 부력 유동의 분해가 몇 배 빨라지고 메모리는 3분의 1로 줄어듭니다.** `solve_low_mach_buoyant_flow`는 이제 큰 계를 Boussinesq 풀이처럼 분해합니다. 중첩 분할 순서를 풀이마다 한 번만 만들고, 열역학 압력은 마지막에 둡니다. 64 × 64 격자의 Ra 1e6 공동(미지수 약 54,000개)은 334 s 대신 101 s, 2.1 GB 대신 0.75 GB가 듭니다. Newton 횟수와 중력 단계는 같고, 장과 Nusselt 수는 그 크기의 1e-14 이하만큼 바뀝니다. 작은 계는 이전 분해와 비트를 그대로 둡니다. `factor_fill`은 새 분해의 값입니다. 이 경우 19.6 대신 6.9입니다. [저마하 부력 유동](packages/galerkin/low_mach_buoyant_flow.md).
