# Added

## English

- `simcase`: **`species.transport2d` warns when its mesh cannot hold a concentration.** A fast reaction in a layer thinner than the elements gave a wrong total rate without a word, 29 % too large in one case, while the balance closed. `W-CONCENTRATION-LAYER` now names the place and an element size (steady runs). `W-CONCENTRATION-RANGE` reports a concentration above or below every prescribed, bulk and initial one where nothing makes or uses the species, as beside an outflow layer with `"supg"`. The solutions do not change; `simcase run --strict` now stops on both unless they are accepted. [Page](docs/packages/simcase/species_transport2d.md#results).

## 한국어

- `simcase`: **`species.transport2d`가 메시가 농도를 담지 못하면 경고합니다.** 요소보다 얇은 층에서 일어나는 빠른 반응은 수지가 닫히는데도 총 반응량을 말없이 틀리게 냈습니다. 한 사례에서는 29 % 컸습니다. 이제 `W-CONCENTRATION-LAYER`가 위치와 요소 크기를 알립니다(정상 풀이). `W-CONCENTRATION-RANGE`는 화학종을 만들거나 쓰는 것이 없는데 모든 지정·벌크·초기 농도보다 높거나 낮은 농도를 알립니다. `"supg"`를 쓴 유출 층 옆이 그 예입니다. 해는 바뀌지 않으며, 승인하지 않으면 `simcase run --strict`가 두 경고에서 멈춥니다. [문서](packages/simcase/species_transport2d.md#결과).
