"""CrossrCfg: project config for crossr on top of zrdbase's ProjectCfg."""
from zrdcfg import ProjectCfg              # zrdbase\src\zrdcfg.py (ZRDBASE_PATH)


class CrossrCfg(ProjectCfg):
    def __init__(self, rel_paths, **kw):
        self._rel_paths = dict(rel_paths)
        super().__init__(**kw)

    def build_paths(self):
        """path_<name> = path_proj + relative path (blank stays blank)."""
        for name, rel in self._rel_paths.items():
            setattr(self, f'path_{name}', self.path_proj + rel if rel else '')
