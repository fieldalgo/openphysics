# Fixed

## English

- `simcase`: **`mechanics.contact2d` and `mechanics.contact3d` say when the elements are too large for the contact (`W-CONTACT-RESOLUTION`).** A contact smaller than an element carried no force although the surfaces overlapped, and a contact zone of one or two elements gave a largest pressure up to about three times too high, without a word. Both are named now, and so are pressures that alternate from node to node near a Poisson's ratio of 0.5. Results are unchanged. `mechanics.contact3d` takes `accept`, and `--strict` stops at the code, which `mechanics.explicit_dynamics3d` raises for small rigid spheres too. [3D contact](docs/packages/simcase/mechanics_contact3d.md#results).

## 한국어

- `simcase`: **`mechanics.contact2d`와 `mechanics.contact3d`가 접촉에 비해 요소가 크면 알립니다(`W-CONTACT-RESOLUTION`).** 닿는 자리가 요소보다 작으면 면이 겹치는데도 힘이 없었고, 접촉 자리에 요소가 한두 개면 최대 압력이 세 배쯤까지 높게 나왔지만 아무 말이 없었습니다. 이제 둘 다 알리고, 푸아송 비가 0.5에 가까울 때 절점마다 번갈아 높고 낮은 압력도 알립니다. 결과는 바뀌지 않습니다. `mechanics.contact3d`가 `accept`를 받습니다. `--strict`는 이 코드에서 멈추며, 작은 강체 구를 쓴 `mechanics.explicit_dynamics3d`에서도 마찬가지입니다. [3D 접촉](packages/simcase/mechanics_contact3d.md#결과).
