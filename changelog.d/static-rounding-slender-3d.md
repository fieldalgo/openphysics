# Fixed

## English

- `galerkin`, `simcase`: **static 3D elasticity of slender bodies is no longer wrong through rounding without a word.** At length/thickness 5000 ten-node tetrahedra were up to 3 % off and 27-node hexahedra 50 %. The factored solves now correct the displacement against the element stresses until it settles, report what is left (`relative_rounding_estimate`, `relative_strain_rounding_estimate`, and `rounding` in the document summaries) and refuse what does not settle, on second-order cells from a length/thickness of about 2200 at a Poisson ratio of 0.49 and 3800 at 0.3. `mechanics.crack3d` and `mechanics.contact3d` summaries have `rounding` too, and a printed report says when it was not checked. Results change where the correction exceeds 1e-8 of the displacement or 1e-6 of the strain. [Rounding in slender bodies](docs/packages/galerkin/elasticity3d.md#rounding-in-slender-bodies).

## 한국어

- `galerkin`, `simcase`: **가늘고 긴 물체의 3D 정적 탄성이 반올림 때문에 말없이 틀리지 않습니다.** 길이/두께 5000에서 10절점 사면체는 최대 3 %, 27절점 육면체는 50 % 틀렸습니다. 이제 분해로 푸는 풀이는 요소 응력을 기준으로 변위를 자리 잡을 때까지 보정하고, 남은 크기를 알리며(`relative_rounding_estimate`, `relative_strain_rounding_estimate`, 문서 요약의 `rounding`), 자리 잡지 않으면 거부합니다. 2차 요소에서는 길이/두께가 푸아송 비 0.49에서 약 2200, 0.3에서 약 3800부터 거부될 수 있습니다. `mechanics.crack3d`와 `mechanics.contact3d` 요약에도 `rounding`이 있고, 확인하지 않은 풀이는 인쇄되는 보고에 그렇게 적습니다. 보정이 변위의 1e-8이나 변형률의 1e-6을 넘는 곳에서는 결과가 바뀝니다. [가늘고 긴 물체의 반올림](packages/galerkin/elasticity3d.md#가늘고-긴-물체의-반올림).
