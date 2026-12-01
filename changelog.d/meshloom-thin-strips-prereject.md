# Changed

## English

- meshloom: **a thin strip across facets that would need more points than the cap is refused before boundary recovery.** An input edge with a partner edge two steps away in the edge graph, on no common facet, that runs along all of it a distance D away needs about L / (2D) - 1 points (as thin parts of one facet do); when the sum over the input exceeds the cap (`max_points`, or 5,000,000 when it is derived), `generate3d` and `mesh_plc` raise `RefineError` ("thin strips: …") within seconds instead of refining for hours. Inputs whose estimate is within the cap mesh as before. [meshloom](docs/packages/meshloom/overview.md).

## 한국어

- meshloom: **상한보다 많은 점이 필요한, facet을 건너는 얇은 띠를 경계 복원 전에 거부합니다.** 변 그래프에서 두 단계 안이고 facet을 공유하지 않는 짝 변이 거리 D로 그 변 전체를 따라가면 약 L / (2D) - 1개 점이 필요하다고 봅니다(한 facet의 얇은 부분과 같은 셈). 입력 전체의 합이 상한(`max_points`, 유도할 때는 5,000,000)을 넘으면 `generate3d`와 `mesh_plc`는 몇 시간 세분화하는 대신 몇 초 안에 `RefineError`("thin strips: …")를 냅니다. 어림이 상한 안인 입력은 전과 같이 메시됩니다. [meshloom](packages/meshloom/overview.md).
