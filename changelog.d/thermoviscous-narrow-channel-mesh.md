# Fixed

## English

- `galerkin.thermoviscous_acoustics`: **a warning when elements are too long for a narrow channel.** The mesh check used the free wavelength, but in a channel thinner than the boundary layers sound changes over a much shorter length 1/|K|. A closed 4 µm gap 20 mm long with 5 elements gave an end pressure wrong by a large factor at 1 kHz, silently. The solve now estimates |K| from the distance between the walls and warns where |K| times the element length is above 0.3.

## 한국어

- `galerkin.thermoviscous_acoustics`: **좁은 통로에 요소가 너무 길면 경고합니다.** 메시 확인이 자유 공간의 파장을 썼지만, 경계층보다 얇은 통로에서 소리는 훨씬 짧은 길이 1/|K|에 걸쳐 변합니다. 높이 4 µm, 길이 20 mm인 닫힌 틈을 요소 5개로 풀면 1 kHz에서 끝 압력이 경고 없이 크게 틀렸습니다. 이제 벽 사이 거리로 |K|를 추정하고, |K|와 요소 길이의 곱이 0.3을 넘는 곳에서 경고합니다.
