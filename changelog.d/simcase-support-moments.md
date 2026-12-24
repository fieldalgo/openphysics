# Added

## English

- `simcase` `mechanics.elasticity3d` and `mechanics.thermoelastic3d`: **the summary gives the moment of each support**, `reaction_moment_by_support`, about the centroid of its faces, on tetrahedra and hexahedra. A bolt hole held `"fixed"` takes part of the load's moment itself, so its force is not that of the bolt: 185 N where the bolts of a bracket carry 592 N, and nothing said so; with another arm it is too large instead. The page now shows how to get the bolt force with rigid links. Displacements, stresses and forces do not change. [The force in the bolts of a bracket](docs/packages/simcase/mechanics_connections3d.md#the-force-in-the-bolts-of-a-bracket).

## 한국어

- `simcase` `mechanics.elasticity3d`와 `mechanics.thermoelastic3d`: **요약이 지지마다의 모멘트를 냅니다.** `reaction_moment_by_support`이며, 지지 면의 도심에 대한 값이고 사면체와 육면체에서 모두 나옵니다. `"fixed"`로 잡은 볼트 구멍은 하중의 모멘트 일부를 스스로 받아 그 힘이 볼트의 힘이 아닙니다. 받침의 볼트가 592 N을 받는 곳에서 185 N이 나왔고, 그것을 말하는 곳이 없었습니다. 팔의 모양이 다르면 거꾸로 너무 크게 나옵니다. 이제 문서가 강체 링크로 볼트 힘을 얻는 법을 보여 줍니다. 변위, 응력, 힘은 바뀌지 않습니다. [받침을 잡는 볼트의 힘](packages/simcase/mechanics_connections3d.md).
