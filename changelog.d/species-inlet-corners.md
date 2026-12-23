# Fixed

## English

- `galerkin`, `simcase`: **an inlet with a prescribed concentration carries it whichever boundary is written first; results of documents with the inlet before the walls change.** Where `prescribed_concentration` values met at a corner, the boundary written last set the shared node, so an inlet written before the walls lost advective inflow without a word: 20.8 % at 0.5 mm and 5.2 % at 0.125 mm in a 2 mm channel, steady and transient. The node now takes the value of the boundary through which the more fluid enters. Documents with the walls first keep their concentrations bit for bit. Two inlets that meet cannot both be kept: the summary's `prescribed_inflow` has the requested and the actual inflow, `corner_nodes_taken_from` the nodes, and `W-PRESCRIBED-INFLOW` warns above 1 %. The balance's `diffusive_inflow` now counts such a node at the boundary that set its value; the total is unchanged. [Species transport](docs/packages/simcase/species_transport2d.md#results).

## 한국어

- `galerkin`, `simcase`: **농도를 지정한 입구가 어느 경계를 먼저 적든 그 농도를 그대로 싣습니다. 입구를 벽보다 먼저 적은 문서의 결과가 바뀝니다.** `prescribed_concentration` 값이 모서리에서 만나면 나중에 적은 경계가 절점의 값을 정해, 벽보다 먼저 적은 입구는 이류 유입을 말없이 잃었습니다. 2 mm 채널에서 0.5 mm 요소는 20.8 %, 0.125 mm 요소는 5.2 %였고 정상과 과도에서 같았습니다. 이제 유체가 더 많이 들어오는 경계의 값을 씁니다. 벽을 먼저 적은 문서의 농도는 비트까지 그대로입니다. 만나는 입구 둘은 둘 다 지킬 수 없으므로, 요약의 `prescribed_inflow`가 요청한 유입과 실제 유입을, `corner_nodes_taken_from`이 절점 수를 적고, 1 %를 넘으면 `W-PRESCRIBED-INFLOW`가 경고합니다. 수지의 `diffusive_inflow`는 이런 절점을 값을 정한 경계에 셉니다. 합계는 그대로입니다. [화학종 수송](packages/simcase/species_transport2d.md#결과).
