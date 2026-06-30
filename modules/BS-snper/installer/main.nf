// Install and compile BS-SNPer from github
// samtools 0.1.19 is bundled
// Requires: perl, git, gcc/g++

process BSSNPER_INSTALL {
  tag "Installing BS-snper"
  label 'process_single'

  conda "${moduleDir}/environment.yml"

  container "${workflow.containerEngine == 'singularity' ?
    'docker://ghcr.io/karlssonlaboratory/perl-git-c-toolkit:7fe652d' :
    'ghcr.io/karlssonlaboratory/perl-git-c-toolkit:7fe652d'}"

  output:
  path("BS-Snper"), emit: bssnper_dir

  script:
  """
  git clone https://github.com/hellbelly/BS-Snper.git
  cd BS-Snper
  git checkout d4a24460b2a1ce7513e30d083f9c3d5d321d8fd0

  # Will compile
  bash BS-Snper.sh

  # Verify the binary was built
  test -f rrbsSnp && echo "Installation success" || { echo "Installation failed"; exit 1; }
  """
}