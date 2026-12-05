Download
==================================

FLUXOS is hosted on GitHub. Clone the repository — submodules are not used, so
a plain ``git clone`` is sufficient. This is the documentation of **version 1**
(branch ``version_1``). Version 2 (branch ``version_2_dev``) adds MPI and
multi-GPU runs of the regular mesh, dry-tile skipping, load balancing and
solver fixes; see its own documentation and README. For version 1:

.. code-block:: bash

   git clone -b version_1 https://github.com/ue-hydro/FLUXOS_cpp.git
   cd FLUXOS_cpp

   # version 2 instead:  git clone -b version_2_dev https://github.com/ue-hydro/FLUXOS_cpp.git

Once inside the checkout, proceed to :doc:`Containers` for the recommended
container-based build path (Docker on laptops, Apptainer on HPC) or to the
OS-specific native build guides (:doc:`Linux`, :doc:`MacOS`, :doc:`Windows`).

