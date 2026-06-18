from ase._4.plugins.calculator import CalculatorPlugin

__ase_plugins__ = {
    CalculatorPlugin(
        name='fflux',
        long_name='FFLUX',
        implementation='ase_fflux.calculator.FFLUX',
        configurable=True,
    )
}
