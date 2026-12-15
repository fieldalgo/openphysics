# Changed

## English

- `galerkin`: **the transfer prototype finds the nearest source boundary point for many points at once.** The exact point-to-triangle search of `galerkin.coupling.transfer3d` now works on blocks of points instead of one point at a time, with the same candidates, results and tie rule, so meshes with curved faces, where many target points lie just outside the source, transfer in seconds. A study script measures the transfer in the refinement schemes of the 7d acceptance case TR3b.

## 한국어

- `galerkin`: **전달 시제품이 가장 가까운 원본 경계 점을 여러 점에 대해 한꺼번에 찾습니다.** `galerkin.coupling.transfer3d`의 정확한 점-삼각형 탐색이 이제 점을 하나씩이 아니라 블록 단위로 처리합니다. 후보, 결과, 동률 규칙은 같아서, 대상 점이 원본 바로 밖에 많이 놓이는 곡면 메시도 몇 초 안에 전달합니다. 연구 스크립트가 7d 인수 사례 TR3b의 세분화 방식으로 전달을 측정합니다.
