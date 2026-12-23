# Changed

## English

- `galerkin`: **a large 3D frame no longer copies its factor to check for a mechanism.** Above 3,000 unknowns `galerkin.frame3d` reads the pivots only when a condition estimate from three solves is at most 1e-9, as the 3D wave solvers do; the refusal is still decided by the pivots with the same threshold, 1e-12. Peak memory of a 12 × 12 × 24 space frame (19,872 unknowns): 0.81 to 0.57 GiB. A long chain of slender members is ill-conditioned and still reads them.

## 한국어

- `galerkin`: **큰 3D 프레임이 메커니즘을 검사하려고 인수를 복사하지 않습니다.** 미지수가 3,000개를 넘으면 `galerkin.frame3d`는 3D 파동 풀이처럼 풀이 세 번으로 얻은 조건수 추정이 1e-9 이하일 때만 피벗을 읽습니다. 거부 여부는 전과 같은 문턱 1e-12로 피벗이 정합니다. 12 × 12 × 24 입체 프레임(미지수 19,872개)의 최대 메모리가 0.81 GiB에서 0.57 GiB로 줄었습니다. 가는 부재가 길게 이어진 사슬은 조건수가 커서 여전히 피벗을 읽습니다.
