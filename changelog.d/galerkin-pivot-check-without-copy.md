# Changed

## English

- `galerkin`: **the direct 3D acoustic, Maxwell and radiation solves no longer copy their factor to check for a resonance, and reach larger meshes in the same memory.** The check read the pivots through SciPy's `lu.U`, which copies L and U. The pivots are now read only when a condition estimate from three solves is at most 1e-9; the refusal is still decided by the pivots with the same threshold, and agreed with the former check on all 45 systems of three ladders through a resonance. Order-1 guide: peak memory 4.17 to 2.58 GiB at 92,460 free unknowns; 221,712 free unknowns now solve within a 13 GiB limit (8.89 GiB, 509 s), where the check ran out of memory before. [Driven 3D electric field](docs/packages/galerkin/maxwell3d.md).

## 한국어

- `galerkin`: **직접 푸는 3D 음향·Maxwell·방사 풀이가 공진을 검사하려고 인수를 복사하지 않으며, 같은 메모리로 더 큰 메시를 풉니다.** 이전 검사는 SciPy의 `lu.U`로 피벗을 읽었고, 이때 L과 U가 모두 복사되었습니다. 이제 풀이 세 번으로 얻은 조건수 추정이 1e-9 이하일 때만 피벗을 읽습니다. 거부 여부는 전과 같은 문턱으로 피벗이 정하며, 공진을 가로지르는 세 사다리의 계 45개 모두에서 이전 검사와 판정이 같았습니다. 1차 도파관: 자유 미지수 92,460개에서 최대 메모리가 4.17 GiB에서 2.58 GiB로 줄었고, 전에는 검사에서 메모리가 모자라던 221,712개가 13 GiB 제한 안에서 풀립니다(8.89 GiB, 509 s). [구동 3D 전기장](packages/galerkin/maxwell3d.md).
