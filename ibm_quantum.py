"""Helper module to connect to IBM Quantum Platform using project .env credentials."""

from __future__ import annotations

import os
from pathlib import Path

from dotenv import load_dotenv
from qiskit_ibm_runtime import QiskitRuntimeService

PROJECT_ROOT = Path(__file__).resolve().parent
ENV_PATH = PROJECT_ROOT / ".env"


def get_service() -> QiskitRuntimeService:
    """Initialize QiskitRuntimeService from the project's .env file."""
    load_dotenv(dotenv_path=ENV_PATH)

    api_key = os.getenv("IBM_QUANTUM_API_KEY")
    if not api_key:
        raise ValueError(f"IBM_QUANTUM_API_KEY is not set in {ENV_PATH}")

    channel = os.getenv("IBM_QUANTUM_CHANNEL", "ibm_quantum_platform")
    plan = os.getenv("IBM_QUANTUM_PLAN", "open")
    instance = os.getenv("IBM_QUANTUM_INSTANCE") or None

    kwargs: dict = {
        "channel": channel,
        "token": api_key,
    }
    if instance:
        kwargs["instance"] = instance
    else:
        kwargs["instance"] = "auto"
        if plan:
            kwargs["plans_preference"] = [plan]

    return QiskitRuntimeService(**kwargs)


def verify_setup() -> None:
    """Verify Qiskit, Aer local simulation, and IBM Quantum API authentication (uses 0 QPU time)."""
    import qiskit
    import qiskit_aer
    import qiskit_ibm_runtime
    from qiskit import QuantumCircuit
    from qiskit_aer import AerSimulator

    print(f"qiskit: {qiskit.__version__}")
    print(f"qiskit-ibm-runtime: {qiskit_ibm_runtime.__version__}")
    print(f"qiskit-aer: {qiskit_aer.__version__}")

    # Quick local Bell-state simulation (0s QPU usage)
    qc = QuantumCircuit(2)
    qc.h(0)
    qc.cx(0, 1)
    qc.measure_all()
    counts = AerSimulator().run(qc, shots=256).result().get_counts()
    print(f"Local Aer Bell-state check: {counts}")

    # Connect to IBM Quantum Platform (read-only check, 0s QPU usage)
    service = get_service()
    print(f"Channel: {service.channel}")
    print(f"Active instance: {service.active_instance()}")

    try:
        usage = service.usage()
        print(f"Usage info: {usage}")
    except Exception as exc:
        print(f"Usage info unavailable: {exc}")

    backends = service.backends(operational=True, simulator=False)
    print(f"Operational real QPUs ({len(backends)}):")
    for backend in backends:
        status = backend.status()
        print(f"  - {backend.name}: {backend.num_qubits} qubits (pending jobs: {status.pending_jobs})")


if __name__ == "__main__":
    verify_setup()
