# Fixed

## English

- `galerkin.phase_change` (region solve) and `galerkin.phase_change3d`: **the liquid fraction of an isothermal region is read from the enthalpy.** A node a few ulp of enthalpy above the top of an isothermal plateau has a temperature that rounds to the melting temperature itself, and its liquid fraction was 0 because off the plateau it was set by T > T_m. An insulated box melted by a uniform source to exactly the latent heat reported a mean liquid fraction off by 0.18 to 0.33. A node above the top is now liquid and one below the bottom solid, as its enthalpy says; the temperatures, enthalpies and heats are unchanged. The one-material `solve_phase_change_heat` already read f from H ([phase change](docs/packages/galerkin/phase_change.md)).

## 한국어

- `galerkin.phase_change`(영역 풀이)와 `galerkin.phase_change3d`: **등온 영역의 액상 분율을 엔탈피로 읽습니다.** 등온 평탄부 꼭대기보다 엔탈피가 몇 ulp 높은 노드는 온도가 융해 온도 자체로 반올림되고, 평탄부 밖에서는 T > T_m으로 분율을 정했기 때문에 액상 분율이 0이었습니다. 균일 열원으로 꼭 잠열만큼 녹인 단열 상자의 평균 액상 분율이 0.18~0.33 틀렸습니다. 이제 꼭대기 위의 노드는 액체, 바닥 아래의 노드는 고체로 엔탈피가 말하는 대로이며, 온도·엔탈피·열은 바뀌지 않습니다. 한 재료 `solve_phase_change_heat`는 이미 H로 f를 읽었습니다([상변화](packages/galerkin/phase_change.md)).
