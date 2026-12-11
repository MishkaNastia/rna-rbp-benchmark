"""CORAL inference with reusable stages, built on the original CORAL classes.

The original repository (``cfg.model.repo``) is an external dependency and is never edited.
``loading`` puts it on ``sys.path`` and loads the weights; ``model`` holds our subclasses of the
original classes. Import ``model`` only after ``loading.add_coral_repo`` has run.
"""
