# Added

## English

- `galerkin`: **the acoustics code without a PML is checked against an independent assembly.** Since the PML's criterion (d) stopped comparing digests, an arithmetic change of the driven or mode solve without a PML was caught only where the scikit-fem cross-check's inputs reached it: 12 of 37 tried changes (a complex velocity, a prescribed pressure, per-region materials, several tags of one kind, released faces and the modal mass of the mode solve) passed every fast acoustics test. A new test, registered before it was run, assembles the same discrete problem with NumPy only (P1 closed forms, P2 exact integration) on a two-region box with complex velocities, impedances and a prescribed pressure. It asserts a driven backward error ≤ 1e-12 and mode residual, Rayleigh quotient and modal mass ≤ 1e-10. All 37 changes are caught, and the bounds are ratios of norms, so they hold on any CPU kernel (met at three NumPy SIMD levels and both forced OpenBLAS kernels). The file joins the forced-kernel CI list. [3D acoustics](docs/packages/galerkin/acoustics3d.md#arithmetic-without-a-pml-independent-assembly).

## 한국어

- `galerkin`: **PML 없는 음향 코드를 독립 조립과 비교합니다.** PML 판정 (d)가 다이제스트 비교를 그만둔 뒤, PML 없는 구동·모드 풀이의 산술 변경은 scikit-fem 대조의 입력이 닿는 곳에서만 잡혔습니다. 시도한 변경 37개 중 12개(복소 속도, 지정 압력, 영역별 재료, 같은 종류 태그 여러 개, 모드 풀이의 해방면과 모드 질량)가 빠른 음향 시험을 모두 통과했습니다. 실행 전에 등록한 새 시험은 같은 이산 문제를 NumPy만으로 조립합니다(P1 닫힌 꼴, P2 정확 적분). 두 영역 상자에 복소 속도·임피던스와 지정 압력을 주고, 구동 후방 오차 ≤ 1e-12, 모드 잔차·레일리 몫·모드 질량 ≤ 1e-10을 확인합니다. 변경 37개를 모두 잡고, 임계값이 노름 비율이라 어느 CPU 커널에서나 성립합니다(NumPy SIMD 세 수준과 강제 OpenBLAS 커널 두 개에서 충족). 이 파일은 강제 커널 CI 목록에도 들어갑니다. [3D 음향](packages/galerkin/acoustics3d.md#pml-없는-산술-독립-조립).
