# QPAD on Perlmutter GPU nodes

See [docs/Install-QPAD-Perlmutter.md](../../../docs/Install-QPAD-Perlmutter.md).

| File | Use |
|---|---|
| `env.sh` | loads the modules, in every new shell |
| `scaling.sh` | times QPAD on 1 to 4 GPUs of one node |
| `time_qpad.sh` | times the CUDA, Kokkos and CPU versions |

The build settings are in `config/make.perlmutter`.
