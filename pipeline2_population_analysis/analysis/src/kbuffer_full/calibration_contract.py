"""Per-recording calibration admission, separate from historical reproduction.

A contract records an externally established physical validation; this module
checks scope, completeness and content identity, not laboratory truth. An
equation or a successful stored-wave reproduction alone cannot create one.
"""
from __future__ import annotations

import ast
import hashlib
from pathlib import Path
from typing import Any, Mapping

import numpy as np


class CalibrationContractError(ValueError):
    pass


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def evaluate_expression(expression: str, voltage: np.ndarray) -> np.ndarray:
    """Evaluate full arithmetic in one voltage coordinate without Python eval."""
    values = np.asarray(voltage, dtype=float)
    operations = {ast.Add: np.add, ast.Sub: np.subtract, ast.Mult: np.multiply,
                  ast.Div: np.divide, ast.Pow: np.power}
    def visit(node):
        if isinstance(node, ast.Expression):
            return visit(node.body)
        if isinstance(node, ast.Constant) and type(node.value) in (int, float):
            return float(node.value)
        if isinstance(node, ast.Name) and node.id == 'V':
            return values
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
            return visit(node.operand) * (-1 if isinstance(node.op, ast.USub) else 1)
        if isinstance(node, ast.BinOp) and type(node.op) in operations:
            return operations[type(node.op)](visit(node.left), visit(node.right))
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == 'exp' and len(node.args) == 1 and not node.keywords:
            return np.exp(visit(node.args[0]))
        raise CalibrationContractError('Unsupported calibration expression syntax')
    try:
        with np.errstate(over='raise', invalid='raise', divide='raise'):
            result = np.broadcast_to(visit(ast.parse(expression.replace('^', '**'), mode='eval')), values.shape).copy()
    except (SyntaxError, FloatingPointError, ValueError, OverflowError, TypeError) as exc:
        raise CalibrationContractError(f'Invalid calibration expression: {exc}') from exc
    if not np.isfinite(result).all():
        raise CalibrationContractError('Non-finite calibration output')
    return result


def select_contract(contracts: list[dict], row: Mapping[str, Any]) -> dict | None:
    keys = ('AnimalID', 'Region', 'ProtocolID', 'Repeat')
    found = [c for c in contracts if all(str(c.get(k)) == str(row.get(k)) for k in keys)]
    if len(found) > 1:
        raise CalibrationContractError('Ambiguous calibration contracts for recording')
    return found[0] if found else None


def validate_contract(contract: Mapping[str, Any], row: Mapping[str, Any]) -> None:
    if contract.get('Status') != 'SENSOR_CALIBRATION_VALIDATED':
        raise CalibrationContractError('Physical calibration is not validated')
    for name in ('ContractID', 'SensorID', 'SessionID', 'Expression', 'ValidationMethod',
                 'CalibrationUncertaintyDescription', 'CalibrationInputUnits'):
        if not isinstance(contract.get(name), str) or not contract[name].strip():
            raise CalibrationContractError(f'Missing {name}')
    for name in ('SensorSessionValidated', 'StandardsValidated', 'ChannelValidated',
                 'GainValidated', 'ZeroReferenceValidated', 'CalibrationFitValidated'):
        if contract.get(name) is not True:
            raise CalibrationContractError(f'{name} requires explicit validated evidence')
    for name in ('AnimalID', 'Region', 'ProtocolID', 'Repeat'):
        if str(contract.get(name)) != str(row.get(name)) or contract.get(name) in ('', '*', None):
            raise CalibrationContractError(f'Calibration scope mismatch: {name}')
    source = row.get('DATFile', row.get('SourceFile'))
    if source is None or Path(str(source)).resolve() != Path(str(contract.get('SourceFile', ''))).resolve():
        raise CalibrationContractError('Calibration source recording mismatch')
    if str(contract.get('Channel')) != str(row.get('SelectedKChannel', row.get('KChannel', row.get('Channel')))):
        raise CalibrationContractError('Calibration channel mismatch')
    if contract.get('RawUnits') != row.get('Units') or contract.get('RawUnits') not in ('V', 'mV'):
        raise CalibrationContractError('Raw units mismatch or unsupported')
    if contract.get('ConcentrationUnits') != 'mM' or contract.get('StandardsDefinition') != 'TOTAL_K_mM':
        raise CalibrationContractError('Concentration standards must explicitly represent total K in mM')
    if contract.get('VoltageCoordinate') != 'ABSOLUTE_ACQUISITION':
        raise CalibrationContractError('Expected absolute acquisition voltage; independently zeroed input is not interchangeable')
    for name in ('InputGain', 'InputOffset', 'CalibrationValidationError'):
        value = contract.get(name)
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not np.isfinite(value):
            raise CalibrationContractError(f'Invalid {name}')
    if contract['InputGain'] == 0 or contract['CalibrationValidationError'] < 0:
        raise CalibrationContractError('Invalid gain or validation error')
    for path_key, hash_key in [('SourceFile', 'SourceSHA256'), ('CalibrationSourceFile', 'CalibrationSHA256'),
                               ('ValidationEvidenceFile', 'ValidationEvidenceSHA256')]:
        path, digest = contract.get(path_key), contract.get(hash_key)
        if not isinstance(path, str) or not Path(path).is_file() or not isinstance(digest, str) or sha256_file(path) != digest:
            raise CalibrationContractError(f'Missing or stale evidence: {path_key}/{hash_key}')
    if row.get('WaveCacheNPZ'):
        path = Path(str(row['WaveCacheNPZ']))
        if not path.is_file() or sha256_file(path) != contract.get('WaveCacheSHA256'):
            raise CalibrationContractError('Missing or stale waveform cache content hash')
    # Syntax and coordinate validation; the observed full range is checked at application.
    evaluate_expression(contract['Expression'], np.array([contract['InputOffset']]))


def apply_contract(raw: np.ndarray, contract: Mapping[str, Any], *, raw_baseline: float) -> dict[str, Any]:
    """Apply an already validated absolute-voltage transfer; preserve origin.

    The excursion is f(g*V+o)-f(g*Vbaseline+o), never f(g*(V-Vbaseline)).
    Caller must first validate_contract against the observed recording row.
    """
    raw = np.asarray(raw, dtype=float)
    if not np.isfinite(raw).all() or not np.isfinite(raw_baseline):
        raise CalibrationContractError('Non-finite raw voltage/baseline')
    coordinate = contract['InputGain'] * raw + contract['InputOffset']
    baseline_coordinate = contract['InputGain'] * raw_baseline + contract['InputOffset']
    concentration = evaluate_expression(contract['Expression'], coordinate)
    baseline = float(evaluate_expression(contract['Expression'], np.array([baseline_coordinate]))[0])
    return dict(concentration=concentration, delta_concentration=concentration - baseline,
                baseline_concentration=baseline, calibration_input=coordinate)
