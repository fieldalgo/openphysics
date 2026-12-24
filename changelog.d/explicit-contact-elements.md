# Changed

## English

- `galerkin`, `simcase`: **explicit dynamics says when a contact patch has too few elements (`CoarseContactWarning`, `W-CONTACT-COARSE`).** An elastic ball on a rigid plane with about one element from the middle of its contact patch to its edge bounced off after as little as 0.66 of Hertz's contact time, and nothing said so. Every surface that touches fewer than 3 elements is reported now, and `contact_patch_elements` and the summary's `elements_to_edge` give the count. A whole face that hits a plane is not reported. Other results are unchanged. The static contact solves no longer report a count of exactly 3 or 6 because of rounding. [Limits](docs/packages/galerkin/explicit_dynamics3d.md#limits).

## 한국어

- `galerkin`, `simcase`: **양함수 동역학이 접촉 자리에 요소가 모자란 경우를 알립니다(`CoarseContactWarning`, `W-CONTACT-COARSE`).** 접촉 자리의 가운데에서 가장자리까지 요소가 1개쯤인 탄성 공은 강체 평면에서 헤르츠 접촉 시간의 0.66배 만에 튀어 나왔는데 아무 말이 없었습니다. 이제 닿은 자리의 요소가 3개보다 적은 면을 모두 알리고, `contact_patch_elements`와 요약의 `elements_to_edge`에 그 수를 줍니다. 면 전체가 평면에 부딪치는 경우는 알리지 않습니다. 다른 결과는 바뀌지 않습니다. 정적 접촉 풀이는 수가 꼭 3이나 6일 때 반올림 때문에 알리던 것을 멈춥니다. [한계](packages/galerkin/explicit_dynamics3d.md#한계).
