# Test-only provider distributions

Sources of the third-party providers that
[`tests/simcase/test_provider_contract.py`](../../test_provider_contract.py) builds into
wheels, installs with pip into a temporary folder and discovers through their
`openphysics.providers` entry points in a fresh process. They are written against the
published [provider contract](../../../../docs/packages/simcase/providers.md), protocol 1,
and use only names it documents. They are never installed into the test environment itself.

| Module | Distribution | Entry point | What it is |
|---|---|---|---|
| `contract_echo.py` | `openphysics-contract-provider` | `contract-echo` | a working provider of two kinds, `contract.echo` and `contract.sum`, that together use every protocol 1 manifest key and value |
| `contract_broken.py` | `openphysics-contract-broken` | `contract-broken` | fails to import |
| `contract_future.py` | `openphysics-contract-future` | `contract-future` | declares protocol 2 |
| `contract_thief.py` | `openphysics-contract-thief` | `contract-thief` | claims the built-in type `thermal.steady2d` |

`contract_check.py` is the script the fresh process runs; it prints one JSON report.
