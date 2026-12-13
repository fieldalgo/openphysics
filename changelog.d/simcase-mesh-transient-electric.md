# Added

## English

- simcase: **`solve_transient_heat3d` and `solve_electric3d`, mesh-level solves for Studio's CAD routes.** The first solves transient heat on a mesh from `mesh3d_from_mesher` by backward Euler and checks every interval's energy balance as `thermal.transient3d` does; a fixed face may start at another temperature than the rest. The second solves steady electric conduction on the regions that have an electrical conductivity, the others insulating, and returns the potential, current density, Joule heat density and terminal currents on the whole mesh. [Steady 3D heat](docs/packages/simcase/thermal_steady3d.md).

## 한국어

- simcase: **Studio CAD 경로를 위한 메시 수준 풀이 `solve_transient_heat3d`와 `solve_electric3d`.** 앞의 것은 `mesh3d_from_mesher`의 메시에서 후진 오일러로 과도 열전도를 풀고, 구간마다 에너지 수지를 `thermal.transient3d`처럼 검사합니다. 고정 면은 나머지와 다른 온도에서 시작할 수 있습니다. 뒤의 것은 전기전도도가 있는 영역에서 정상 전기전도를 풀고(나머지는 절연), 전위·전류밀도·줄 발열 밀도·단자 전류를 메시 전체에 대해 돌려줍니다. [정상 3D 열전도](packages/simcase/thermal_steady3d.md).
