def __init_plugin__(app=None):
    from pymol.plugins import addmenuitemqt
    from .main import launch_plugin

    addmenuitemqt("PDB2Graph", launch_plugin)