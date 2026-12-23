# Added

## English

- `simcase`: **Charged-particle tracing documents.** `em.charged_particles3d` runs `galerkin.particle_tracing.trace_charged_particles_3d` from a JSON file and the command line, on one version 1 `3d` component: the electrostatic field of prescribed potentials is solved in the same document on the same mesh (or is uniform), with an optional uniform magnetic field. Particles are released in named groups from points or a grid; walls stop, reflect or release them by boundary name. The summary counts how every particle ended and, per boundary, the arrivals with their times and speeds. Every array equals the direct engine call bit for bit. physmat gains the outputs `particle_speed`, `end_time` and `step_rotation`, document places for `particle_charge` and `particle_mass`, and the diagnostic `W-TRACE-LIMITED`, which carries each warning of the tracing engines. [Particle tracing documents](docs/packages/simcase/tracing3d.md).

## 한국어

- `simcase`: **전하 입자 추적 문서.** `em.charged_particles3d`가 `galerkin.particle_tracing.trace_charged_particles_3d`를 JSON 파일과 명령줄에서 실행합니다. 형상은 버전 1 `3d` 구성 요소 하나입니다. 지정 전위의 정전기장을 같은 문서가 같은 메시에서 풀거나 균일 전기장을 쓰고, 균일 자기장을 더할 수 있습니다. 입자는 이름 붙은 무리로 점이나 격자에서 놓고, 벽은 경계 이름으로 멈추거나 튀기거나 내보냅니다. 요약은 입자가 어떻게 끝났는지와 경계마다 도착한 개수·시각·속력을 셉니다. 모든 배열이 엔진을 직접 부른 결과와 비트까지 같습니다. physmat에는 출력 `particle_speed`·`end_time`·`step_rotation`, `particle_charge`와 `particle_mass`의 문서 자리, 추적 엔진의 경고를 전하는 진단 `W-TRACE-LIMITED`가 더해집니다. [입자 추적 문서](packages/simcase/tracing3d.md).
