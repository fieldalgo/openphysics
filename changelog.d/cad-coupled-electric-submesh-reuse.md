# Changed

## English

- `simcase`: **a coupled run builds its conducting sub-mesh once and reuses it for every electric solve.** `solve_electric3d` takes an optional per-run `cache`. The steady and transient coupled Joule loops and the three-field (electric, heat, structure) loop pass one. The sub-mesh is built again whenever the mesh, the set of conducting tetrahedra or the fixed-potential names change. Records are byte-identical to before, with the same iteration counts (41 records of the coupled, study, thermoelastic and electric test files, compared without their run, measured and document entries).

## 한국어

- `simcase`: **결합 실행이 전도 부분 메시를 한 번 만들어 모든 전기 풀이에 다시 씁니다.** `solve_electric3d`가 실행마다 쓰는 선택적 `cache`를 받습니다. 정상·과도 결합 Joule 루프와 세 필드(전기·열·구조) 루프가 이를 넘깁니다. 메시, 전도 사면체 집합, 고정 전위 이름 중 하나라도 바뀌면 부분 메시를 다시 만듭니다. 기록은 이전과 바이트 단위로 같고 반복 횟수도 같습니다(결합·연구·열탄성·전기 시험 파일의 기록 41개를 run·measured·document 항목을 빼고 비교).
