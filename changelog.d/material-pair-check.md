# Added

## English

- `simcase`: **a document says when the properties of one material cannot belong together.** Steel written with 7.85 kg/m³ or with 200 MPa passed `--strict`, because each value alone could be a gas or a rubber. `W-MATERIAL-PAIR` judges combinations with a narrow range over ordinary uniform materials, such as the speed of sound in a solid, the thermal diffusivity and the ratio of the two conductivities, and names the value that would mend them. A homogenized winding, a filled polymer, a foam or a material made up on purpose is acknowledged with `accept` on one of its values. Results are unchanged. [Properties that do not go together](docs/packages/simcase/document_format.md#properties-that-do-not-go-together).

## 한국어

- `simcase`: **한 재료의 물성이 함께 있을 수 없는 값이면 문서가 알립니다.** 밀도를 7.85 kg/m³으로, 또는 영률을 200 MPa로 적은 강철이 `--strict`를 지나갔습니다. 값 하나씩은 기체나 고무일 수 있기 때문입니다. `W-MATERIAL-PAIR`는 고체의 음속, 열확산율, 두 전도율의 비처럼 균질한 보통 재료에서 범위가 좁은 조합을 보고, 고치면 맞게 되는 값을 적어 줍니다. 균질화한 권선, 가루를 채운 고분자, 폼, 일부러 만든 재료는 값 하나에 `accept`를 적어 받아들입니다. 결과는 바뀌지 않습니다. [함께 있을 수 없는 물성](packages/simcase/document_format.md#함께-있을-수-없는-물성).
