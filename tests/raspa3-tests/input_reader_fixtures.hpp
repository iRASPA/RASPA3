#pragma once

#include <string_view>

// Embedded InputReader simulation + sidecar data for raspa3 unit tests.
namespace input_reader_fixtures
{
inline constexpr std::string_view kTmmcSimulationJson =
R"CIF({
  "SimulationType" : "MonteCarloTransitionMatrix",
  "NumberOfProductionCycles" : 200000,
  "NumberOfInitializationCycles" : 100000,
  "PrintEvery" : 5000,

  "Systems" : [
    {
      "Type" : "Framework",
      "Name" : "tobacco-667",
      "HeliumVoidFraction" : 0.29,
      "NumberOfUnitCells" : [1, 1, 1],
      "ExternalTemperature" : 111.58,
      "ExternalPressure" : 36000,
      "ChargeMethod" : "None",
      "MacroStateUseBias" : true,
      "MacroStateMinimumNumberOfMolecules" : 0,
      "MacroStateMaximumNumberOfMolecules" : 84
    }
  ],

  "Components" : [ 
    {
      "Name" : "methane",
      "MoleculeDefinition" : "example_definitions",
      "TranslationProbability" : 1.0,
      "ReinsertionProbability" : 1.0,
      "SwapProbability" : 1.0,
      "CreateNuMberofmolecules" : 10
    }
  ]
}
)CIF";

inline constexpr std::string_view kTmmcForceFieldJson =
R"CIF({
  "PseudoAtoms" :
  [
    {
      "name" : "Zn",
      "framework" : true,
      "print_to_output" : true,
      "element" : "Zn",
      "print_as" : "Zn",
      "mass" :  65.390,
      "charge" : 0.0
    },
    {
      "name" : "N",
      "framework" : true,
      "print_to_output" : true,
      "element" : "N",
      "print_as" : "N",
      "mass" :  14.0,
      "charge" : 0.0
    },
    {
      "name" : "O",
      "framework" : true,
      "print_to_output" : true,
      "element" : "O",
      "print_as" : "O",
      "mass" :  12.0,
      "charge" : 0.0
    },
    {
      "name" : "C",
      "framework" : true,
      "print_to_output" : true,
      "element" : "C",
      "print_as" : "C",
      "mass" :  12.0,
      "charge" : 0.0
    },
    {
      "name" : "H",
      "framework" : true,
      "print_to_output" : true,
      "element" : "H",
      "print_as" : "H",
      "mass" :  1.0,
      "charge" : 0.0
    },
    {
      "name" : "CH4",
      "framework" : false,
      "print_to_output" : true,
      "element" : "C",
      "print_as" : "C",
      "mass" : 16.04246,
      "charge" :  0.0,
      "source" : "M. G. Martin et al., J. Chem. Phys. 2001, 114, 7174-7181"
    }
  ],
  "SelfInteractions" : 
  [
    {
      "name" : "Zn",
      "type" : "lennard-jones",    
      "parameters" : [62.39, 2.46]
    },
    {
      "name" : "N",
      "type" : "lennard-jones",    
      "parameters" : [34.72, 3.26]
    },
    {
      "name" : "O",
      "type" : "lennard-jones",    
      "parameters" : [30.19, 3.12]
    },
    {
      "name" : "C",
      "type" : "lennard-jones",    
      "parameters" : [52.83, 3.43]
    },
    {
      "name" : "H",
      "type" : "lennard-jones",    
      "parameters" : [22.14, 2.57]
    },
    {
      "name" : "CH4",
      "type" : "lennard-jones",    
      "parameters" : [148.0, 3.73],
      "source" : "M. G. Martin et al., J. Chem. Phys. 2001, 114, 7174-7181."
    }
  ],
  "MixingRule" : "Lorentz-Berthelot",
  "TruncationMethod" : "truncated",
  "TailCorrections" : false
}
)CIF";

inline constexpr std::string_view kTobacco667Cif =
R"CIF(data_POSCAR
  _audit_creation_date              2014-09-24
  _audit_creation_method            'ToBaCCo'
  _symmetry_space_group_name_H-M    'P1'
  _symmetry_Int_Tables_number       1
  _symmetry_cell_setting            triclinic
  loop_
  _symmetry_equiv_pos_as_xyz
 x,y,z
_cell_length_a 30.6926
_cell_length_b 30.5613
_cell_length_c 30.5598
_cell_angle_alpha 90.002600
_cell_angle_beta 89.912100
_cell_angle_gamma 89.920700
loop_
  _atom_site_label
  _atom_site_type_symbol
  _atom_site_fract_x
  _atom_site_fract_y
  _atom_site_fract_z
 C  C 0.18613 1.24339 0.18676
 C  C 0.16704 1.22512 0.22425
 C  C 0.18530 1.18772 0.24353
 C  C 0.22280 1.16873 0.22536
 C  C 0.24191 1.18695 0.18791
 C  C 0.22362 1.22431 0.16868
 H  H 0.13752 1.23935 0.23779
 H  H 0.23654 1.13929 0.23966
 H  H 0.23800 1.23783 0.13917
 C C 0.81438 0.75527 0.18676
 C C 0.77684 0.77367 0.16817
 C C 0.75792 0.81103 0.18682
 C C 0.77642 0.82992 0.22420
 C C 0.81392 0.81159 0.24283
 C C 0.83282 0.77423 0.22417
 H H 0.76296 0.75963 0.13872
 H H 0.76230 0.85936 0.23811
 H H 0.86236 0.76062 0.23816
 C C 0.81358 1.24337 -0.18626
 C C 0.83204 1.22456 -0.22383
 C C 0.81324 1.18719 -0.24252
 C C 0.77584 1.16875 -0.22369
 C C 0.75737 1.18752 -0.18616
 C C 0.77618 1.22485 -0.16752
 H H 0.86149 1.23837 -0.23787
 H H 0.76170 1.13933 -0.23754
 H H 0.76229 1.23878 -0.13795
 C C 0.18670 0.75790 -0.18897
 C C 0.16809 0.77696 -0.22623
 C C 0.18671 0.81456 -0.24470
 C C 0.22411 0.83292 -0.22592
 C C 0.24274 0.81388 -0.18866
 C C 0.22407 0.77632 -0.17026
 H H 0.13865 0.76314 -0.24013
 H H 0.23813 0.86251 -0.23958
 H H 0.23795 0.76210 -0.14090
 C C 0.56650 1.05989 -0.01178
 H H 0.56707 1.05956 0.02362
 C C 0.59673 1.08498 -0.03490
 H H 0.62060 1.10421 -0.01731
 C C 0.53574 1.03395 -0.07805
 H H 0.51262 1.01325 -0.09473
 C C 0.56546 1.05858 -0.10246
 H H 0.56488 1.05706 -0.13787
 N N 0.53676 1.03512 -0.03352
 C C 0.43340 1.01179 0.06161
 H H 0.43281 0.97640 0.06136
 C C 0.40312 1.03497 0.08667
 H H 0.37919 1.01743 0.10595
 C C 0.46421 1.07800 0.03549
 H H 0.48737 1.09463 0.01471
 C C 0.43445 1.10246 0.06008
 H H 0.43502 1.13787 0.05846
 Zn Zn 0.49996 0.99918 0.00073
 N N 0.46318 1.03348 0.03675
 C C 0.53567 0.96432 0.07943
 N N 0.53669 0.96311 0.03490
 C C 0.56644 0.93825 0.01309
 C C 0.59669 0.91314 0.03614
 C C 0.56541 0.93968 0.10377
 C C 0.43349 0.98692 -0.06004
 C C 0.40329 0.96392 -0.08519
 C C 0.43452 0.89624 -0.05883
 C C 0.46421 0.92052 -0.03415
 N N 0.46320 0.96505 -0.03526
 H H 0.51253 0.98510 0.09615
 H H 0.56701 0.93855 -0.02231
 H H 0.62060 0.89386 0.01849
 H H 0.56485 0.94125 0.13918
 H H 0.43293 1.02231 -0.05967
 H H 0.37945 0.98161 -0.10443
 H H 0.43509 0.86082 -0.05736
 H H 0.48731 0.90376 -0.01344
 C C 0.40351 1.08071 0.08570
 C C 0.59633 1.08414 -0.08064
 C C 0.40368 0.91818 -0.08440
 C C 0.59632 0.91405 0.08188
 C C -0.01219 0.56623 1.05987
 H H 0.02305 0.56688 1.05963
 C C -0.03537 0.59654 1.08496
 H H -0.01797 0.62055 1.10426
 C C -0.07802 0.53519 1.03377
 H H -0.09450 0.51191 1.01300
 C C -0.10247 0.56498 1.05838
 H H -0.13772 0.56431 1.05680
 N N -0.03369 0.53630 1.03503
 C C 0.06126 0.43259 1.01199
 H H 0.06116 0.43192 0.97659
 C C 0.08618 0.40229 1.03527
 H H 0.10551 0.37826 1.01779
 C C 0.03492 0.46363 1.07811
 H H 0.01412 0.48688 1.09466
 C C 0.05936 0.43385 1.10266
 H H 0.05761 0.43451 1.13806
 Zn Zn 0.00062 0.49935 0.99918
 N N 0.03637 0.46249 1.03359
 C C 0.07912 0.53522 0.96454
 N N 0.03479 0.53624 0.96323
 C C 0.01316 0.56608 0.93833
 C C 0.03621 0.59643 0.91325
 C C 0.10345 0.56506 0.93994
 C C -0.05977 0.43251 0.98665
 C C -0.08471 0.40219 0.96352
 C C -0.05819 0.43358 0.89597
 C C -0.03371 0.46339 0.92037
 N N -0.03502 0.46236 0.96490
 H H 0.09569 0.51202 0.98536
 H H -0.02208 0.56666 0.93854
 H H 0.01872 0.62039 0.89392
 H H 0.13870 0.56449 0.94158
 H H -0.05956 0.43194 1.02204
 H H -0.10395 0.37824 0.98112
 H H -0.05658 0.43417 0.86056
 H H -0.01303 0.48661 0.90370
 C C 0.08504 0.40279 1.08100
 C C -0.08090 0.59603 1.08403
 C C -0.08375 0.40260 0.91779
 C C 0.08175 0.59605 0.91425
 C C 1.06003 -0.01125 0.56690
 H H 1.05975 0.02414 0.56758
 C C 1.08509 -0.03448 0.59710
 H H 1.10433 -0.01698 0.62107
 C C 1.03405 -0.07742 0.53589
 H H 1.01335 -0.09401 0.51267
 C C 1.05863 -0.10192 0.56557
 H H 1.05709 -0.13733 0.56488
 N N 1.03526 -0.03289 0.53704
 C C 1.01194 0.06234 0.43346
 H H 0.97670 0.06216 0.43292
 C C 1.03500 0.08739 0.40308
 H H 1.01751 0.10673 0.37912
 C C 1.07789 0.03607 0.46425
 H H 1.09446 0.01524 0.48744
 C C 1.10222 0.06063 0.43439
 H H 1.13748 0.05895 0.43491
 Zn Zn 0.99944 0.00148 0.50023
 N N 1.03356 0.03742 0.46328
 C C 0.96488 0.08027 0.53628
 N N 0.96365 0.03575 0.53727
 C C 0.93894 0.01401 0.56718
 C C 0.91399 0.03714 0.59763
 C C 0.94040 0.10468 0.56621
 C C 0.98697 -0.05923 0.43339
 C C 0.96396 -0.08439 0.40314
 C C 0.89669 -0.05792 0.43479
 C C 0.92098 -0.03323 0.46452
 N N 0.96531 -0.03441 0.46334
 H H 0.98554 0.09694 0.51301
 H H 0.93921 -0.02138 0.56773
 H H 0.89481 0.01955 0.62165
 H H 0.94198 0.14009 0.56566
 H H 1.02222 -0.05892 0.43269
 H H 0.98149 -0.10368 0.37912
 H H 0.86143 -0.05642 0.43552
 H H 0.90437 -0.01249 0.48782
 C C 1.08054 0.08634 0.40341
 C C 1.08421 -0.08022 0.59656
 C C 0.91842 -0.08356 0.40373
 C C 0.91491 0.08288 0.59728
 C C 0.16676 0.27797 1.16641
 C C 0.14902 0.30784 1.14779
 C C 0.12750 0.34187 1.12526
 C C 0.10849 0.37011 1.10541
 C C -0.16558 0.72071 1.16697
 C C -0.14720 0.69086 1.14889
 C C -0.12490 0.65686 1.12701
 C C -0.10519 0.62866 1.10774
 C C -0.16656 0.27793 0.83356
 C C -0.14844 0.30778 0.85178
 C C -0.12658 0.34177 0.87394
 C C -0.10736 0.36997 0.89356
 C C 0.16580 0.72117 0.83172
 C C 0.14759 0.69121 0.84969
 C C 0.12546 0.65708 0.87145
 C C 0.10589 0.62878 0.89063
 C C 1.16514 0.16833 0.27821
 C C 1.14670 0.15055 0.30817
 C C 1.12438 0.12896 0.34231
 C C 1.10472 0.10988 0.37064
 C C 1.16698 -0.16527 0.72085
 C C 1.14895 -0.14678 0.69109
 C C 1.12712 -0.12436 0.65720
 C C 1.10788 -0.10457 0.62909
 C C 0.83464 -0.16725 0.27936
 C C 0.85275 -0.14893 0.30914
 C C 0.87479 -0.12683 0.34306
 C C 0.89431 -0.10740 0.37119
 C C 0.83280 0.16726 0.72272
 C C 0.85068 0.14897 0.69269
 C C 0.87233 0.12675 0.65848
 C C 0.89141 0.10711 0.63010
 C C 0.27857 1.16567 0.16755
 C C 0.30847 1.14717 0.14982
 C C 0.34254 1.12477 0.12828
 C C 0.37081 1.10501 0.10923
 C C 0.72082 1.16680 -0.16512
 C C 0.69102 1.14881 -0.14679
 C C 0.65707 1.12702 -0.12454
 C C 0.62891 1.10780 -0.10488
 C C 0.27927 0.83454 -0.16767
 C C 0.30907 0.85260 -0.14948
 C C 0.34300 0.87460 -0.12750
 C C 0.37114 0.89409 -0.10817
 C C 0.72124 0.83164 0.16594
 C C 0.69132 0.84956 0.14773
 C C 0.65724 0.87127 0.12560
 C C 0.62899 0.89043 0.10603
)CIF";

inline constexpr std::string_view kNvtSimulationJson =
R"CIF({
  "SimulationType" : "MolecularDynamics",
  "NumberOfProductionCycles" : 1000000,
  "NumberOfInitializationCycles" : 1000,
  "NumberOfEquilibrationCycles" : 10000,
  "PrintEvery" : 10000,
  
  "Systems" : 
  [
    {
      "Type" : "Box",
      "BoxLengths" : [30.0, 30.0, 30.0],
      "ExternalTemperature" : 300.0,
      "ChargeMethod" : "None",
      "Ensemble" : "NVT",
      "ComputeMSD" : true,
      "SampleMSDEvery" : 10,
      "WriteMSDEvery" : 5000
    }
  ],

  "Components" : 
  [ 
    {
      "Name" : "methane",
      "TranslationProbability" : 0.5,
      "ReinsertionProbability" : 0.5,
      "CreateNumberOfMolecules" : 100
    }
  ]
}
)CIF";

inline constexpr std::string_view kBoxForceFieldJson =
R"CIF({
  "PseudoAtoms" :
  [
    {
      "name" : "CH4",
      "framework": false,
      "print_to_output" : true,
      "element" : "C",  
      "print_as" : "C",  
      "mass" : 16.04246, 
      "charge" :  0.0,
      "source" : "M. G. Martin et al., J. Chem. Phys. 2001, 114, 7174-7181"
    }
  ],
  "SelfInteractions" : 
  [
    {
      "name" : "CH4",
      "type" : "lennard-jones",    
      "parameters" : [158.5, 3.72],
      "source" : "M. G. Martin et al., J. Chem. Phys. 2001, 114, 7174-7181."
    }
  ],
  "MixingRule" : "Lorentz-Berthelot",
  "TruncationMethod" : "shifted",
  "TailCorrections" : false
}
)CIF";

inline constexpr std::string_view kMuvtSimulationJson =
R"CIF({
  "SimulationType" : "MolecularDynamics",
  "NumberOfProductionCycles" : 100000,
  "NumberOfInitializationCycles" : 1000,
  "NumberOfEquilibrationCycles" : 10000,
  "PrintEvery" : 1000,

  "Systems" :
  [
    {
      "Type" : "Box",
      "BoxLengths" : [30.0, 30.0, 30.0],
      "ExternalTemperature" : 300.0,
      "ExternalPressure" : 1.0e6,
      "ChargeMethod" : "None",
      "Ensemble" : "MuVT"
    }
  ],

  "Components" :
  [
    {
      "Name" : "methane",
      "SwapProbability" : 1.0,
      "CreateNumberOfMolecules" : 50
    }
  ]
}
)CIF";

inline constexpr std::string_view kMuptSimulationJson =
R"CIF({
  "SimulationType" : "MolecularDynamics",
  "NumberOfProductionCycles" : 100000,
  "NumberOfInitializationCycles" : 1000,
  "NumberOfEquilibrationCycles" : 10000,
  "PrintEvery" : 1000,

  "Systems" :
  [
    {
      "Type" : "Box",
      "BoxLengths" : [30.0, 30.0, 30.0],
      "ExternalTemperature" : 300.0,
      "ExternalPressure" : 1.0e6,
      "ChargeMethod" : "None",
      "Ensemble" : "MuPT"
    }
  ],

  "Components" :
  [
    {
      "Name" : "methane",
      "SwapProbability" : 1.0,
      "CreateNumberOfMolecules" : 50
    }
  ]
}
)CIF";

inline constexpr std::string_view kMuptprSimulationJson =
R"CIF({
  "SimulationType" : "MolecularDynamics",
  "NumberOfProductionCycles" : 100000,
  "NumberOfInitializationCycles" : 1000,
  "NumberOfEquilibrationCycles" : 10000,
  "PrintEvery" : 1000,

  "Systems" :
  [
    {
      "Type" : "Box",
      "BoxLengths" : [30.0, 30.0, 30.0],
      "ExternalTemperature" : 300.0,
      "ExternalPressure" : 1.0e6,
      "ChargeMethod" : "None",
      "Ensemble" : "MuPTPR",
      "CellType" : "RegularUpperTriangle"
    }
  ],

  "Components" :
  [
    {
      "Name" : "methane",
      "SwapProbability" : 1.0,
      "CreateNumberOfMolecules" : 50
    }
  ]
}
)CIF";

}  // namespace input_reader_fixtures
