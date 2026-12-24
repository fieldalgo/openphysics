# Added

## English

- `galerkin`, `simcase`, `physmat`: **a steady species run warns when a reaction eats a species within one element.** On a coarse mesh the inflow of a fast reaction could be 13 % too large without a word. The engine warns with `UnresolvedReactionLayerWarning`, a document with `W-REACTION-LAYER` at the species, and both say how much smaller the elements should be; `simcase run --strict` exits 3, and `accept` acknowledges it. No solution changes; transient runs are not checked. [Page](docs/packages/galerkin/species_transport.md#a-reaction-layer-thinner-than-an-element).

## 한국어

- `galerkin`, `simcase`, `physmat`: **정상 화학종 풀이가 요소 하나 안에서 화학종을 없애는 반응을 경고합니다.** 거친 메시에서는 빠른 반응의 유입이 13 % 커도 아무 말이 없었습니다. 엔진은 `UnresolvedReactionLayerWarning`으로, 문서는 화학종 자리의 `W-REACTION-LAYER`로 경고하고 요소를 몇 배 작게 할지 말합니다. `simcase run --strict`는 3으로 끝나고 `accept`로 승인합니다. 답은 바뀌지 않으며 시간 계산은 검사하지 않습니다. [문서](packages/galerkin/species_transport.md#요소보다-얇은-반응층).
