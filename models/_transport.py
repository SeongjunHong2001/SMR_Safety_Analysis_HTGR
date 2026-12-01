"""State dependencies of bidirectional finite-volume energy transport."""


def channel_energy_dependencies(energy_ids, enthalpy, face_flow, inlet, outlet):
    enthalpies = [inlet, *((enthalpy, i) for i in range(len(energy_ids))), outlet]
    return {eq: (*enthalpies[i:i + 3], (face_flow, i), (face_flow, i + 1))
            for i, eq in enumerate(energy_ids)}
