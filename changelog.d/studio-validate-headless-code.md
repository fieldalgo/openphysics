# Fixed

## English

- `simcase` Studio: **`/api/validate`'s refusal of a headless document carries a coded diagnostic.** A format 0.3 document whose physics Studio leaves to Python and the CLI (`thermal.steady2d`, `thermal.transient2d`, `electric.steady2d`, `joule.steady2d`, `joule.temperature2d`, `mechanics.elasticity2d`, `mechanics.thermoelastic2d`) was answered `{"ok": false, "error": "Studio unsupported: …"}` with no code or path, unlike every other refused reply. It now also carries `diagnostics` with one `E-CONTRACT` at `physics.<name>.type`, whose message is that sentence; the `error` text is unchanged. [simcase overview](docs/packages/simcase/overview.md).

## 한국어

- `simcase` Studio: **`/api/validate`가 헤드리스 문서를 거부할 때 코드가 붙은 진단을 담습니다.** Studio가 Python과 CLI에 맡기는 물리(`thermal.steady2d`, `thermal.transient2d`, `electric.steady2d`, `joule.steady2d`, `joule.temperature2d`, `mechanics.elasticity2d`, `mechanics.thermoelastic2d`)의 형식 0.3 문서는 다른 거부 응답과 달리 코드나 경로 없이 `{"ok": false, "error": "Studio unsupported: …"}`로 답했습니다. 이제 그 문장을 메시지로 하는 `physics.<name>.type`의 `E-CONTRACT` 하나를 `diagnostics`에 함께 담고, `error` 텍스트는 그대로입니다. [simcase 개요](packages/simcase/overview.md).
