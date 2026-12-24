# Added

## English

- `galerkin`, `simcase`: **a thin film whose gap closes within an element now says so.** An inclined pad on a coarse mesh could carry 32 % too little load and 40 % too much flow without a word. The film solvers warn (`gap_ratio_per_element`) when the gap changes by more than 1.3 times within one element along the flow, and say how much finer the mesh should be; `simcase run --strict` exits 3 as for the other film warnings. No solution changes. Few elements along a film are still not warned of. [Page](docs/packages/galerkin/thin_film.md#when-the-thin-film-assumption-fails).

## 한국어

- `galerkin`, `simcase`: **요소 안에서 간격이 좁아지는 얇은 막을 경고합니다.** 거친 메시로 푼 경사 패드는 하중이 32 % 작고 유량이 40 % 커도 아무 말이 없었습니다. 이제 흐름을 따라 요소 하나 안에서 간격이 1.3배 넘게 바뀌면 막 풀이가 경고하고(`gap_ratio_per_element`) 메시를 얼마나 잘게 할지 말합니다. `simcase run --strict`는 다른 막 경고와 같이 3으로 끝납니다. 답은 바뀌지 않습니다. 막을 따라 요소가 적은 것은 여전히 경고하지 않습니다. [문서](packages/galerkin/thin_film.md#얇은-막-가정이-깨질-때).
