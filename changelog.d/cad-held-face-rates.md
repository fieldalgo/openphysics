# Changed

## English

- Studio CAD: the heat rate of a `fixed_temperature` condition and the current of a `potential` condition are read from the residual assembled over all bodies. Where a held node is reached by held faces of several bodies, each body keeps its own residual, and a bonded contact gets none of it. A face that meets a bonded contact at an edge no longer gives the contact part of its rate. For example, two bonded plates whose closed form is 500 A gave 481 A at h = 2 mm. Each body balances exactly, and `power_w` equals the bodies' Joule heat. Runs now write `cad-steady-heat-v4`, `cad-transient-heat-v2`, `cad-electric-v2`, `cad-joule-v2`, `cad-structural-v2` and `cad-sweep-v2`. The server still reads, summarizes and exports records of the earlier names as written. Where no held face reaches a bonded contact, the values are unchanged bit for bit. [CAD support](docs/packages/simcase/cad_support.md).

## 한국어

- Studio CAD: `fixed_temperature` 조건의 열량과 `potential` 조건의 전류를 모든 바디에 걸쳐 조립한 잔차에서 읽습니다. 여러 바디의 붙잡힌 면이 닿는 절점에서는 각 바디가 제 잔차를 갖고, 접합 접촉은 아무것도 받지 않습니다. 그래서 접합 접촉과 모서리에서 만나는 면이 더는 제 값의 일부를 접촉에 주지 않습니다. 예를 들어 닫힌 형식이 500 A인 접합 두 판이 h = 2 mm에서 481 A였습니다. 바디마다 균형이 정확하고 `power_w`는 바디들의 Joule 열과 같습니다. 실행은 이제 `cad-steady-heat-v4`, `cad-transient-heat-v2`, `cad-electric-v2`, `cad-joule-v2`, `cad-structural-v2`, `cad-sweep-v2`를 씁니다. 서버는 예전 이름의 기록도 쓰인 그대로 읽고, 요약하고, 내보냅니다. 붙잡힌 면이 접합 접촉에 닿지 않는 곳의 값은 비트까지 그대로입니다. [CAD 지원](docs/packages/simcase/cad_support.md).
