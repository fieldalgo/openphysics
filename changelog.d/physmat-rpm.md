# Added

## English

- `physmat`: **`rpm` for `angular_velocity`.** `"3000 rpm"` is 314.159 rad/s, so a document can write `"rotor_speed": "1500 rpm"` for `em.rotating_machine2d`, in Studio too. It is not a frequency: a frequency refuses `rpm`, and an angular velocity refuses `Hz`. [Units](docs/packages/physmat/units.md).

## 한국어

- `physmat`: **`angular_velocity`의 `rpm`.** `"3000 rpm"`은 314.159 rad/s입니다. 그래서 `em.rotating_machine2d` 문서에 `"rotor_speed": "1500 rpm"`이라고 쓸 수 있고 Studio에서도 됩니다. 진동수가 아닙니다. 진동수는 `rpm`을, 각속도는 `Hz`를 거부합니다. [단위](packages/physmat/units.md).
