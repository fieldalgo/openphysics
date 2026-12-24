# Added

## English

- `simcase`: **The oil film of a ball, roller or gear contact as a document.** `mechanics.elastohydrodynamic_contact` takes the radii of two bodies (a hollow side negative, a flat side `"flat"`), the load, the surface speeds and an oil as its data sheet gives it, with the temperature of the contact. It returns the film, the pressure and the smallest film over the combined roughness, and says when the surfaces may touch. The pressure-viscosity coefficient is required and never guessed. The oil neither heats up nor yields, so the friction is usually too high, with sliding under high pressure by orders of magnitude, and the film somewhat too thick; warnings and the summary say so. No bearing kinematics. [Lubricated contact documents](docs/packages/simcase/elastohydrodynamic_contact.md).

## 한국어

- `simcase`: **볼, 롤러, 기어 접촉의 유막을 문서로 풉니다.** `mechanics.elastohydrodynamic_contact`는 두 물체의 반지름(오목한 쪽은 음수, 평평한 쪽은 `"flat"`), 하중, 표면 속도, 제품 자료에 적힌 기름 값과 접촉 온도를 받습니다. 막, 압력, 가장 얇은 막과 합성 거칠기의 비를 돌려주고, 표면이 맞닿을 수 있으면 알립니다. 압력-점성 계수는 꼭 주어야 하며 임의로 정하지 않습니다. 기름이 뜨거워지거나 항복하지 않으므로 마찰은 대개 너무 크고 높은 압력에서 미끄러지면 수십~수백 배까지 큽니다. 막은 조금 두껍게 나옵니다. 경고와 요약이 이를 알려 줍니다. 베어링 운동은 다루지 않습니다. [윤활 접촉 문서](packages/simcase/elastohydrodynamic_contact.md).
