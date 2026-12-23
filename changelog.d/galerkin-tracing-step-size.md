# Added

## English

- `galerkin`: `ParticleTrajectories3DResult.step_velocity_change` gives the largest change of each charge's velocity by the electric field in one step, beside the rotation that `step_resolution` gives; `trace_rays_3d` refuses a `ray_direction` whose length overflows, which never ended before. [Particle tracing](docs/packages/galerkin/particle_tracing.md#method).

## 한국어

- `galerkin`: `ParticleTrajectories3DResult.step_velocity_change`가 전하마다 한 단계에 전기장으로 속도가 가장 크게 바뀐 크기를 줍니다. `step_resolution`은 회전각을 줍니다. `trace_rays_3d`는 크기가 넘치는 `ray_direction`을 거부합니다. 전에는 끝나지 않았습니다. [입자 추적](packages/galerkin/particle_tracing.md#방법).
