"""Provider abstraction layer for Processforge.

Providers are the 'how' behind flowsheet declarations — they bridge Processforge
stream/unit definitions to underlying calculation engines (CoolProp, Cantera,
OpenModelica, etc.).

Declare providers in the flowsheet JSON::

    {
      "providers": {
        "cantera": {"type": "cantera", "mechanism": "gri30.yaml"}
      },
      "default_provider": "cantera",
      "units": {
        "R-101": {"type": "CSTR", "provider": "cantera", ...}
      }
    }

The provider fallback logic works as follows:

1. **No ``providers`` block declared**: CoolProp is the automatic default for
   all units and streams. This is the simplest way to use Processforge and
   requires no configuration.

2. **``providers`` block declared with ``coolprop``**: CoolProp becomes the
   default provider. Units and streams may omit the ``provider`` key and will
   automatically use CoolProp. Example::

     {
       "providers": {"coolprop": {"type": "coolprop"}},
       "units": {"tank": {"type": "Tank", "in": [], "out": "out", "P": 101325}}
     }

3. **``providers`` block declared WITHOUT ``coolprop``**: Every unit and stream
   must explicitly set ``provider`` to select which backend performs the
   computation. CoolProp will NOT be used as a fallback. Example::

     {
       "providers": {"openmc": {"type": "openmc"}},
       "units": {
         "tank": {"type": "Tank", "in": [], "out": "out", "provider": "coolprop", "P": 101325}
       }
     }

4. **``default_provider`` set explicitly**: Overrides the automatic fallback
   behavior. If set to a declared provider name, all units without an explicit
   ``provider`` key will use that provider. Example::

     {
       "providers": {"coolprop": {"type": "coolprop"}},
       "default_provider": "coolprop",
       "units": {"tank": {"type": "Tank", "in": [], "out": "out", "P": 101325}}
     }

Omitting a unit-level ``"provider"`` key falls through the above fallbacks
in order.  Existing flowsheets that do not declare a ``providers`` block are
unaffected — CoolProp remains the automatic default.
"""

from .base import AbstractProvider
from .base_jacobian_mixin import BaseJacobianMixin
from .coolprop_provider import CoolPropProvider
from .errors import (
    ProviderCleanupError,
    ProviderConfigError,
    ProviderError,
    ProviderInitError,
    ProviderNotAvailableError,
    ProviderRunError,
    ProviderRuntimeError,
    ProviderValidationError,
)
from .jacobian_contributor import JacobianContributor, ReferenceState
from .reference_state_registry import ReferenceStateRegistry
from .registry import get_provider_class, list_providers, register_provider

__all__ = [
    "AbstractProvider",
    "CoolPropProvider",
    "get_provider_class",
    "list_providers",
    "register_provider",
    # Universal Jacobian AD endpoint public API
    "JacobianContributor",
    "ReferenceState",
    "BaseJacobianMixin",
    "ReferenceStateRegistry",
    # Provider error taxonomy
    "ProviderError",
    "ProviderInitError",
    "ProviderNotAvailableError",
    "ProviderRuntimeError",
    "ProviderCleanupError",
    "ProviderValidationError",
    "ProviderConfigError",
    "ProviderRunError",
]

