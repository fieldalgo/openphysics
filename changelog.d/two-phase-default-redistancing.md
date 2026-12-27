# Changed

## English

- `galerkin`: **`solve_two_phase_flow` keeps the interface when it redistances: the default is now `redistancing="interface_preserving"`.** Results change. The former default, `"geometric"`, lost area in every step, and more with shorter steps: the rising bubble of Hysing et al. at h = 1/40 lost 7.3 % in 3 s at dt = 1/200 and 13.1 % at dt = 1/400, now 0.07 %, and its height, speed and circularity are nearer the published ones. **One case gets worse:** the spurious currents of a drop near rest with strong surface tension grow, at a Laplace number of 400 to 0.16 of the capillary speed instead of 0.02; a finer mesh makes them larger, and mostly no warning is given. For those, and to get the former results bit for bit, give `redistancing="geometric"`. `advect_level_set` and `redistance_level_set` keep their default. [The default redistancing of a flow](docs/packages/galerkin/level_set.md#the-default-redistancing-of-a-flow).

## 한국어

- `galerkin`: **`solve_two_phase_flow`가 재거리화할 때 경계면을 옮기지 않습니다. 기본값이 `redistancing="interface_preserving"`이 되었습니다.** 결과가 바뀝니다. 전의 기본값 `"geometric"`은 걸음마다 면적을 잃었고, 걸음을 줄일수록 더 잃었습니다. Hysing 외의 떠오르는 기포(h = 1/40)는 3초에 dt = 1/200에서 7.3 %, dt = 1/400에서 13.1 %를 잃었는데 이제 0.07 %이고, 높이와 속도와 원형도가 발표된 값에 더 가깝습니다. **나빠지는 경우가 하나 있습니다.** 표면장력이 강한, 정지에 가까운 방울의 기생 흐름이 커집니다. Laplace 수 400에서 모세관 속도의 0.02배이던 것이 0.16배가 되고, 메시를 줄이면 더 커지며, 대개 경고가 없습니다. 이런 문제와, 전의 결과를 비트까지 같게 얻고 싶을 때는 `redistancing="geometric"`을 주십시오. `advect_level_set`과 `redistance_level_set`의 기본값은 그대로입니다. [유동의 기본 재거리화](packages/galerkin/level_set.md#유동의-기본-재거리화).
