# Fixed

## English

- Docs: **3D thermoelasticity's size bound now says that the elastic solve iterates above 10,000 free unknowns.** The "Size" limitation still read "the elastic solve is a direct sparse factorisation" and expected the 100,000-unknown bound to rise or go once that changed. Since galerkin's 3D elastic solve iterates (preconditioned conjugate gradients accepted by a correction test, the factorisation built only when that is not accepted), the paragraph now says so and why the bound stays: a refused iteration falls back to the factorisation, which sets what a run may cost. The card 1 figures at 10 µm (47.74 s, 1,932.8 MiB) are marked as measured on the factorisation before the iteration, with a link to Studio's absolute caps for runs with the iteration on and off. No value or bound changes. [Limitations](docs/packages/simcase/mechanics_thermoelastic3d.md#limitations).

## 한국어

- 문서: **3D 열탄성의 크기 경계가 이제 탄성 풀이가 자유 미지수 10,000개 위에서 반복으로 푼다고 적습니다.** "크기" 한계 문단은 여전히 "탄성 풀이는 직접 희소 분해"라고 적고, 그것이 바뀌면 미지수 100,000개 경계가 올라가거나 없어질 것이라 했습니다. galerkin의 3D 탄성 풀이가 반복(보정 검사로 받아들이는 전처리 켤레기울기법, 받아들여지지 않을 때만 분해)으로 바뀌었으므로, 문단이 이를 적고 경계가 그대로인 까닭을 적습니다: 거부된 반복은 분해로 돌아가고, 실행이 들 수 있는 비용은 분해가 정합니다. 카드 1의 10 µm 수치(47.74초, 1,932.8 MiB)는 반복 전에 분해로 잰 값임을 밝히고, 반복을 켜고 끈 실행은 Studio의 절대 상한에 링크합니다. 값과 경계는 바뀌지 않습니다. [한계](packages/simcase/mechanics_thermoelastic3d.md#한계).
