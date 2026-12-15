"""IPC Toolkit: reusable functions to integrate Incremental Potential Contact
(IPC) into a simulation.

The bindings live in the compiled ``ipctk._ipctk`` extension. We re-export them
here so ``import ipctk`` gives the same flat namespace as always, while the
package can also ship pure-Python modules.
"""

# The extension is compiled for a minimum CPU (e.g., x86-64-v3 for the Linux
# wheels), and its static initializers can already execute those instructions
# while it loads. So we check the CPU with _cpu_check, which is compiled for the
# baseline and loads anywhere, before importing the extension. This turns a
# SIGILL that kills the interpreter into an ImportError that names the problem.
from . import _cpu_check

_missing = _cpu_check.missing_features()
if _missing:
    raise ImportError(
        "This CPU lacks instructions the ipctk extension was compiled to use: "
        f"{', '.join(_missing)}. Build ipctk for this CPU from source with "
        "`pip install --no-binary ipctk ipctk`."
    )
del _missing

from . import _ipctk  # noqa: E402
from ._ipctk import *  # noqa: E402,F401,F403
from ._ipctk import __doc__, __version__  # noqa: E402,F401

# The extension resolves deprecated names in a module-level __getattr__. Star
# imports skip underscore names, so we forward it explicitly.
from ._ipctk import __getattr__  # noqa: E402,F401
