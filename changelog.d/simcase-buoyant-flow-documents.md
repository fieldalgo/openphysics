# Added

## English

- `simcase`: **natural convection documents, `thermal.buoyant2d`.** A 2D region document solves steady laminar Boussinesq convection in its fluid regions together with conduction in its solids, on `galerkin.buoyant_flow`. Separate fluid parts are supported, such as the two air gaps of double glazing, each with its own pressure level. `reference_temperature` and `gravitational_acceleration` are required. A fluid's density, viscosity and specific heat may name a physmat temperature table (dry air, liquid water), evaluated at the reference temperature and never extrapolated. The expansion coefficient is always a number: physmat has none, and 1/T_ref is never assumed. The refusal gives the ideal-gas number to write. New codes:
  - `I-CONTINUATION`: the gravity steps taken;
  - `W-NON-BOUSSINESQ` and `W-TURBULENCE-LIKELY`: the engine's warnings;
  - `W-REST-ABOVE-ONSET`: a fluid heated from below at rest above onset, with the recipe; `W-BACKFLOW-TEMPERATURE`: fluid entering without a temperature;
  - `I-LIBRARY-TEMPERATURE`: a constant library value at another temperature;
  - `W-ROUNDING-RESOLUTION`: temperature differences below the rounding of their absolute level;
  - `E-CONTINUATION-STOPPED`: no result, with the largest fraction of gravity reached.
  
  The summary gives heat rates per boundary, a Nusselt number per enclosed gap, Rayleigh estimates, the fluid parts and the continuation path. Examples: a 50 mm air cavity and a double-glazing unit with 20 mm gaps. A run equals the direct engine call bit for bit, and the SI cavity equals the engine's nondimensional cavity to 3e-14. See [natural convection documents](docs/packages/simcase/buoyant_flow.md).

## 한국어

- `simcase`: **자연 대류 문서 `thermal.buoyant2d`.** 2D 영역 문서가 `galerkin.buoyant_flow`로 유체 영역의 정상 층류 Boussinesq 대류와 고체의 전도를 함께 풉니다. 이중 유리의 두 공기층처럼 서로 떨어진 유체 부분을 쓸 수 있으며, 부분마다 압력 수준이 따로 있습니다. `reference_temperature`와 `gravitational_acceleration`은 필수입니다. 유체의 밀도, 점성, 비열은 physmat 온도 표(건조 공기, 물)를 가리킬 수 있으며, 표는 기준 온도에서 평가하고 밖으로 늘이지 않습니다. 팽창 계수는 늘 숫자입니다: physmat에는 없고 1/T_ref를 가정하지 않으며, 거부 메시지가 써야 할 이상 기체 숫자를 알려 줍니다. 새 코드:
  - `I-CONTINUATION`: 거친 중력 단계;
  - `W-NON-BOUSSINESQ`와 `W-TURBULENCE-LIKELY`: 엔진의 경고;
  - `W-REST-ABOVE-ONSET`: 임계값 위에서 정지한, 아래에서 데운 유체(방법을 알림); `W-BACKFLOW-TEMPERATURE`: 온도 없이 들어오는 유체;
  - `I-LIBRARY-TEMPERATURE`: 다른 온도의 라이브러리 상수 값;
  - `W-ROUNDING-RESOLUTION`: 절대 수준 온도의 반올림보다 작은 온도 차이;
  - `E-CONTINUATION-STOPPED`: 결과 없음, 도달한 중력의 가장 큰 비율을 알림.
  
  요약에는 경계마다 열률, 닫힌 공기층마다 Nusselt 수, Rayleigh 추정, 유체 부분, 연속법 경로가 있습니다. 예제는 50 mm 공기 공동과 20 mm 공기층의 이중 유리입니다. 실행은 엔진을 직접 부른 결과와 비트 단위로 같고, SI 단위 공동은 엔진의 무차원 공동과 3e-14까지 같습니다. [자연 대류 문서](packages/simcase/buoyant_flow.md) 참고.
