# Added

## English

- `simcase`: **`em.magnetostatics2d`, `em.magnetostatics3d`, `em.transient_eddy3d` and `em.moving_conductor3d` say when iron of a constant permeability is past saturation.** A constant `relative_permeability` went to any flux density without a word: a rod of 1000 in the shipped solenoid gives 25 T where its B-H curve gives 1.4 T, and the shipped inrush gives 5.4 A in place of 20 A. Where 1 % or more of a region of 100 or more is above 2 T, the run adds the new warning `W-SATURATION`, with the share, the place and the way to a B-H curve. No result changes. No warning does not mean that the iron is unsaturated. [The limit and what it was judged on](docs/packages/simcase/em_magnetostatics2d.md#iron-past-saturation).

## 한국어

- `simcase`: **`em.magnetostatics2d`, `em.magnetostatics3d`, `em.transient_eddy3d`, `em.moving_conductor3d`가 상수 투자율의 철이 포화를 넘으면 알립니다.** 상수 `relative_permeability`는 자속 밀도가 아무리 커도 말없이 풀렸습니다. 배포 중인 솔레노이드의 막대에 1000을 주면 B-H 곡선의 답은 1.4 T인데 25 T가 나오고, 돌입 전류 예제는 20 A 대신 5.4 A가 나옵니다. 투자율 100 이상인 영역의 1 % 이상이 2 T를 넘으면 새 경고 `W-SATURATION`이 그 몫과 자리, B-H 곡선을 주는 방법을 알립니다. 결과는 바뀌지 않습니다. 경고가 없다고 철이 포화하지 않은 것은 아닙니다. [한계와 판정 근거](packages/simcase/em_magnetostatics2d.md#포화를-넘은-철).
