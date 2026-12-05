# Fixed

## English

- meshloom: **refinement that splits towards a very small input angle without end now stops with a named error.** At some corners where input segments meet at well under a degree, the concentric shells kept splitting towards the apex without the points meeting in doubles, and refinement ran past 600 s (three inputs measured). Refinement now counts the points it places within 10⁻⁶ × the largest absolute input coordinate of each vertex where two input segments meet below 60 degrees, and ends with `RefineError` once one vertex holds more than 50,000: "refinement: the input's small angle at vertex … (its segments meet at … degrees at the least) cannot be refined: more than 50000 points were split towards that vertex, all within … of it, without end; widen the angles at that vertex or join its segments in one facet". The three inputs were refused after 60 to 90 s. Inputs that mesh give the same meshes (at most 1,846 points measured there). [meshloom limits](docs/packages/meshloom/overview.md#limits).

## 한국어

- meshloom: **아주 작은 입력 각을 향해 끝없이 나누던 세분화가 이제 이름 있는 오류로 멈춥니다.** 입력 선분이 1° 훨씬 아래로 만나는 일부 모서리에서 동심 껍질이 점들이 doubles에서 만나지도 않은 채 꼭짓점 쪽으로 계속 나뉘었고, 세분화가 600초를 넘겼습니다(잰 입력 셋). 이제 세분화는 두 입력 선분이 60° 아래로 만나는 꼭짓점마다 입력 좌표의 가장 큰 절댓값 × 10⁻⁶ 안에 놓은 점을 세고, 한 꼭짓점의 점이 50,000개를 넘으면 `RefineError`로 끝납니다: "refinement: the input's small angle at vertex … (its segments meet at … degrees at the least) cannot be refined: more than 50000 points were split towards that vertex, all within … of it, without end; widen the angles at that vertex or join its segments in one facet". 그 세 입력은 60–90초 뒤에 거부되었습니다. 메시되는 입력은 같은 메시를 줍니다(그곳의 점은 잰 것 중 많아야 1,846개). [meshloom 한계](packages/meshloom/overview.md#한계).
