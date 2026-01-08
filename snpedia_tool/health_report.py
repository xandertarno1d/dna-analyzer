"""
Generate a comprehensive health report based on well-studied SNPs.

This module contains expert-curated interpretations for health-related
genetic variants, providing actionable recommendations.

Tabs: Nutrition, Disease Risk, Drug Response, Traits, Carrier Status, Database
"""

import json
from pathlib import Path
from datetime import datetime
from typing import Optional

# =============================================================================
# CURATED SNP DATABASE - Organized by category
# =============================================================================

HEALTH_SNPS = {
    # =========================================================================
    # NUTRITION & METABOLISM
    # =========================================================================
    'rs1801133': {
        'gene': 'MTHFR',
        'name': 'MTHFR C677T',
        'category': 'nutrition',
        'subcategory': 'Folate Metabolism',
        'genotypes': {
            'CC': {
                'risk': 'low',
                'summary': 'Normal MTHFR enzyme activity (100%)',
                'detail': 'You have the common variant with full enzyme function for converting folate to its active form.',
                'recommendations': ['Standard folate intake from diet is sufficient']
            },
            'CT': {
                'risk': 'medium',
                'summary': 'Reduced MTHFR enzyme activity (~65%)',
                'detail': 'Heterozygous for C677T. Your enzyme works at about 65% efficiency.',
                'recommendations': [
                    'Consider methylfolate (L-5-MTHF) instead of folic acid',
                    'Eat folate-rich foods: leafy greens, legumes, asparagus',
                    'Ensure adequate B12 intake'
                ]
            },
            'TT': {
                'risk': 'high',
                'summary': 'Significantly reduced MTHFR enzyme activity (~30%)',
                'detail': 'Homozygous for C677T. Enzyme works at ~30% efficiency. Can lead to elevated homocysteine.',
                'recommendations': [
                    'Strongly consider methylfolate supplementation (400-800mcg)',
                    'Avoid folic acid (synthetic) - use methylfolate',
                    'Ensure adequate B12 (methylcobalamin preferred)',
                    'Consider homocysteine testing'
                ]
            }
        }
    },
    'rs1801131': {
        'gene': 'MTHFR',
        'name': 'MTHFR A1298C',
        'category': 'nutrition',
        'subcategory': 'Folate Metabolism',
        'genotypes': {
            'AA': {'risk': 'low', 'summary': 'Normal enzyme function', 'detail': 'Common variant.', 'recommendations': []},
            'AC': {'risk': 'low', 'summary': 'Slightly reduced activity', 'detail': 'Minimal impact alone.', 'recommendations': []},
            'CC': {'risk': 'medium', 'summary': 'Reduced enzyme activity (~60%)', 'detail': 'May compound with C677T.', 'recommendations': ['Consider methylfolate if combined with C677T variants']},
            'GG': {'risk': 'low', 'summary': 'Normal enzyme function', 'detail': 'Reference genotype.', 'recommendations': []},
            'GT': {'risk': 'low', 'summary': 'Slightly reduced activity', 'detail': 'Minimal impact.', 'recommendations': []},
            'TT': {'risk': 'medium', 'summary': 'Reduced enzyme activity', 'detail': 'May benefit from methylfolate.', 'recommendations': ['Consider methylfolate supplementation']}
        }
    },
    'rs4680': {
        'gene': 'COMT',
        'name': 'COMT Val158Met',
        'category': 'nutrition',
        'subcategory': 'Dopamine & Stress',
        'genotypes': {
            'GG': {
                'risk': 'neutral',
                'summary': 'Warrior genotype - Fast dopamine breakdown',
                'detail': 'Val/Val: COMT works quickly. Handle acute stress well but may have lower baseline dopamine.',
                'recommendations': ['May benefit from tyrosine-rich foods', 'Coffee generally well-tolerated']
            },
            'AG': {
                'risk': 'neutral',
                'summary': 'Mixed genotype - Balanced dopamine',
                'detail': 'Val/Met: Intermediate COMT activity. Balance between stress resilience and focus.',
                'recommendations': ['Balanced approach to stress management']
            },
            'AA': {
                'risk': 'neutral',
                'summary': 'Worrier genotype - Slow dopamine breakdown',
                'detail': 'Met/Met: COMT works slowly. Better focus under normal conditions but more stress-sensitive.',
                'recommendations': ['May be sensitive to caffeine - consider limiting', 'Stress management important', 'Magnesium may help']
            }
        }
    },
    'rs762551': {
        'gene': 'CYP1A2',
        'name': 'Caffeine Metabolism',
        'category': 'nutrition',
        'subcategory': 'Caffeine Response',
        'genotypes': {
            'AA': {
                'risk': 'low',
                'summary': 'Fast caffeine metabolizer',
                'detail': 'You break down caffeine quickly. Coffee may have cardiovascular benefits.',
                'recommendations': ['Coffee generally well-tolerated (3-4 cups OK)', 'Less sleep impact from caffeine']
            },
            'AC': {
                'risk': 'medium',
                'summary': 'Moderate caffeine metabolizer',
                'detail': 'Intermediate metabolism. Effects last longer than fast metabolizers.',
                'recommendations': ['Moderate coffee (1-2 cups)', 'Avoid caffeine after early afternoon']
            },
            'CC': {
                'risk': 'high',
                'summary': 'Slow caffeine metabolizer',
                'detail': 'Caffeine stays in your system longer. May increase cardiovascular risk with high intake.',
                'recommendations': ['Limit to 1 cup or less', 'No caffeine after noon', 'Consider green tea or decaf']
            }
        }
    },
    'rs601338': {
        'gene': 'FUT2',
        'name': 'B12 Absorption (Secretor Status)',
        'category': 'nutrition',
        'subcategory': 'B12 Status',
        'genotypes': {
            'GG': {'risk': 'low', 'summary': 'Secretor - Normal B12 absorption', 'detail': 'Normal gut bacteria support B12.', 'recommendations': []},
            'AG': {'risk': 'low', 'summary': 'Secretor - Normal B12 absorption', 'detail': 'Heterozygous secretor.', 'recommendations': []},
            'AA': {
                'risk': 'medium',
                'summary': 'Non-secretor - Reduced B12 absorption',
                'detail': 'Affects gut bacteria. May have lower B12 despite adequate intake.',
                'recommendations': ['Monitor B12 levels', 'Consider methylcobalamin supplementation', 'Sublingual B12 may absorb better']
            }
        }
    },
    'rs4654748': {
        'gene': 'NBPF3',
        'name': 'Vitamin B6 Levels',
        'category': 'nutrition',
        'subcategory': 'B6 Status',
        'genotypes': {
            'CC': {'risk': 'low', 'summary': 'Normal B6 levels', 'detail': 'Standard metabolism.', 'recommendations': []},
            'CT': {'risk': 'medium', 'summary': 'Slightly lower B6', 'detail': 'May have somewhat lower levels.', 'recommendations': ['Ensure adequate B6 from diet']},
            'TT': {
                'risk': 'medium',
                'summary': 'Lower B6 levels likely',
                'detail': 'Associated with lower circulating B6. Important for neurotransmitters.',
                'recommendations': ['Consider B6 supplementation (P5P form)', 'Good sources: poultry, fish, potatoes, bananas']
            }
        }
    },
    'rs1801198': {
        'gene': 'TCN2',
        'name': 'B12 Transport',
        'category': 'nutrition',
        'subcategory': 'B12 Status',
        'genotypes': {
            'CC': {'risk': 'low', 'summary': 'Efficient B12 transport', 'detail': 'Transcobalamin works well.', 'recommendations': []},
            'CG': {
                'risk': 'medium',
                'summary': 'Moderately reduced B12 transport',
                'detail': 'Somewhat reduced B12 delivery to cells.',
                'recommendations': ['Ensure adequate B12', 'Methylcobalamin form may help']
            },
            'GG': {
                'risk': 'high',
                'summary': 'Reduced B12 transport efficiency',
                'detail': 'May have normal blood B12 but still experience deficiency symptoms.',
                'recommendations': ['Higher B12 intake recommended', 'Use methylcobalamin', 'Consider active B12 testing']
            }
        }
    },
    'rs7041': {
        'gene': 'GC',
        'name': 'Vitamin D Binding',
        'category': 'nutrition',
        'subcategory': 'Vitamin D',
        'genotypes': {
            'TT': {'risk': 'low', 'summary': 'Higher vitamin D retention', 'detail': 'Binding protein holds D well.', 'recommendations': []},
            'GT': {'risk': 'medium', 'summary': 'Moderate D binding', 'detail': 'Intermediate capacity.', 'recommendations': ['Ensure adequate vitamin D']},
            'AC': {'risk': 'medium', 'summary': 'Moderate D binding', 'detail': 'Intermediate capacity.', 'recommendations': ['Ensure adequate vitamin D']},
            'GG': {'risk': 'high', 'summary': 'Lower vitamin D binding', 'detail': 'Faster D clearance, may have lower levels.', 'recommendations': ['May need higher D intake', 'Get levels tested', 'Consider D3 supplementation']},
            'CC': {'risk': 'high', 'summary': 'Lower vitamin D binding', 'detail': 'Reduced binding capacity.', 'recommendations': ['Consider D3 supplementation', 'Test levels regularly']}
        }
    },
    'rs10741657': {
        'gene': 'CYP2R1',
        'name': 'Vitamin D Activation',
        'category': 'nutrition',
        'subcategory': 'Vitamin D',
        'genotypes': {
            'GG': {'risk': 'low', 'summary': 'Efficient D activation', 'detail': 'Liver converts D well.', 'recommendations': []},
            'AG': {'risk': 'medium', 'summary': 'Moderate D activation', 'detail': 'Slightly reduced conversion.', 'recommendations': ['Consider D supplementation in winter']},
            'AA': {'risk': 'high', 'summary': 'Reduced D activation', 'detail': 'Less efficient at activating vitamin D.', 'recommendations': ['Higher D intake likely needed', 'Supplement with D3 (2000-4000 IU)']}
        }
    },
    'rs1695': {
        'gene': 'GSTP1',
        'name': 'Glutathione Detox',
        'category': 'nutrition',
        'subcategory': 'Detoxification',
        'genotypes': {
            'AA': {'risk': 'low', 'summary': 'Normal detox capacity', 'detail': 'GSTP1 enzyme works efficiently.', 'recommendations': ['Maintain antioxidant-rich diet']},
            'AG': {'risk': 'medium', 'summary': 'Moderately reduced detox', 'detail': 'Somewhat reduced glutathione transferase.', 'recommendations': ['Emphasize cruciferous vegetables']},
            'GG': {
                'risk': 'high',
                'summary': 'Reduced detoxification capacity',
                'detail': 'Reduced ability to neutralize certain toxins.',
                'recommendations': ['Prioritize cruciferous vegetables daily', 'Support glutathione: NAC, milk thistle', 'Minimize toxin exposure']
            }
        }
    },
    'rs4988235': {
        'gene': 'LCT',
        'name': 'Lactose Tolerance',
        'category': 'nutrition',
        'subcategory': 'Food Intolerance',
        'genotypes': {
            'TT': {'risk': 'low', 'summary': 'Lactose tolerant', 'detail': 'You produce lactase into adulthood.', 'recommendations': ['Dairy is well-tolerated']},
            'CT': {'risk': 'low', 'summary': 'Lactose tolerant', 'detail': 'One copy sufficient for lactase persistence.', 'recommendations': []},
            'CC': {
                'risk': 'high',
                'summary': 'Lactose intolerant',
                'detail': 'You likely don\'t produce lactase as an adult.',
                'recommendations': ['Limit or avoid dairy', 'Lactase supplements can help', 'Hard cheeses/yogurt may be tolerated']
            }
        }
    },
    'rs1229984': {
        'gene': 'ADH1B',
        'name': 'Alcohol Metabolism',
        'category': 'nutrition',
        'subcategory': 'Alcohol Response',
        'genotypes': {
            'CC': {'risk': 'neutral', 'summary': 'Typical alcohol metabolism', 'detail': 'Common in Europeans. Standard processing.', 'recommendations': ['Standard alcohol guidelines']},
            'CT': {'risk': 'neutral', 'summary': 'Faster alcohol metabolism', 'detail': 'May experience flushing. Protective against alcoholism.', 'recommendations': ['Listen to your body\'s signals']},
            'TT': {'risk': 'neutral', 'summary': 'Very fast metabolism (Asian flush)', 'detail': 'Rapid acetaldehyde production causes flushing.', 'recommendations': ['Don\'t fight through flush - it\'s a warning', 'Increased cancer risk if you drink despite flushing']}
        }
    },
    'rs174546': {
        'gene': 'FADS1',
        'name': 'Omega-3 Conversion',
        'category': 'nutrition',
        'subcategory': 'Fatty Acids',
        'genotypes': {
            'CC': {'risk': 'low', 'summary': 'Efficient omega-3 conversion', 'detail': 'Convert plant ALA to EPA/DHA well.', 'recommendations': ['Plant omega-3s (flax, chia) work for you']},
            'CT': {'risk': 'medium', 'summary': 'Moderate conversion', 'detail': 'Intermediate efficiency.', 'recommendations': ['Include both plant and fish omega-3s']},
            'TT': {
                'risk': 'high',
                'summary': 'Poor omega-3 conversion',
                'detail': 'You need preformed EPA/DHA from fish or algae.',
                'recommendations': ['Fish oil or algae oil essential', 'Plant omega-3s won\'t convert well', 'Fatty fish 2-3x per week']
            }
        }
    },

    # =========================================================================
    # DISEASE RISK
    # =========================================================================
    'rs429358': {
        'gene': 'APOE',
        'name': 'APOE ε4 marker 1',
        'category': 'disease',
        'subcategory': 'Alzheimer\'s & Heart Disease',
        'genotypes': {
            'TT': {
                'risk': 'low',
                'summary': 'No APOE ε4 at this position',
                'detail': 'Combined with rs7412, suggests APOE ε2 or ε3 (protective or neutral).',
                'recommendations': ['Maintain heart-healthy lifestyle for general prevention']
            },
            'CT': {
                'risk': 'high',
                'summary': 'One APOE ε4 allele (ε3/ε4)',
                'detail': 'APOE ε4 increases Alzheimer\'s risk ~3x and cardiovascular risk. NOT deterministic - lifestyle matters enormously.',
                'recommendations': [
                    'Mediterranean or MIND diet strongly recommended',
                    'Regular aerobic exercise (critical for brain health)',
                    'Optimize sleep (7-8 hours)',
                    'Control blood pressure and cholesterol',
                    'Stay mentally and socially active'
                ]
            },
            'CC': {
                'risk': 'high',
                'summary': 'Two APOE ε4 alleles (ε4/ε4)',
                'detail': 'APOE ε4/ε4 increases Alzheimer\'s risk ~12x. Still NOT deterministic - many ε4/ε4 carriers never develop Alzheimer\'s.',
                'recommendations': [
                    'Mediterranean/MIND diet essential',
                    'Regular aerobic exercise (most protective intervention)',
                    'Prioritize sleep quality',
                    'Aggressive cardiovascular risk management',
                    'Consider cognitive screening as you age',
                    'Stay mentally, physically, and socially active'
                ]
            }
        }
    },
    'rs7412': {
        'gene': 'APOE',
        'name': 'APOE ε2 marker',
        'category': 'disease',
        'subcategory': 'Alzheimer\'s & Heart Disease',
        'genotypes': {
            'CC': {'risk': 'neutral', 'summary': 'Common variant (ε3 or ε4)', 'detail': 'See rs429358 for full APOE type.', 'recommendations': []},
            'CT': {'risk': 'low', 'summary': 'APOE ε2 carrier - protective', 'detail': 'ε2 is associated with longevity and lower Alzheimer\'s risk.', 'recommendations': ['You have the protective variant', 'Still maintain healthy lifestyle']},
            'TT': {'risk': 'low', 'summary': 'APOE ε2/ε2 - protective', 'detail': 'Rare protective genotype associated with longevity.', 'recommendations': ['Protective variant - maintain healthy lifestyle']}
        }
    },
    'rs1800562': {
        'gene': 'HFE',
        'name': 'Hemochromatosis C282Y',
        'category': 'disease',
        'subcategory': 'Iron Overload',
        'genotypes': {
            'GG': {'risk': 'low', 'summary': 'No hemochromatosis risk', 'detail': 'Normal iron metabolism.', 'recommendations': []},
            'AG': {'risk': 'medium', 'summary': 'Carrier for hemochromatosis', 'detail': 'Slightly increased iron absorption.', 'recommendations': ['Monitor ferritin periodically', 'Avoid iron supplements unless needed']},
            'AA': {
                'risk': 'high',
                'summary': 'High hemochromatosis risk',
                'detail': 'Homozygous C282Y significantly increases iron overload risk. Iron accumulates in organs.',
                'recommendations': [
                    'Get ferritin tested regularly',
                    'Avoid iron supplements and fortified foods',
                    'Limit vitamin C with meals',
                    'Avoid alcohol (liver damage risk)',
                    'Blood donation removes excess iron',
                    'See a hematologist'
                ]
            }
        }
    },
    'rs7903146': {
        'gene': 'TCF7L2',
        'name': 'Type 2 Diabetes Risk',
        'category': 'disease',
        'subcategory': 'Diabetes',
        'genotypes': {
            'CC': {'risk': 'low', 'summary': 'Lower diabetes risk', 'detail': 'No risk allele for this major diabetes gene.', 'recommendations': ['Maintain healthy weight for prevention']},
            'CT': {
                'risk': 'medium',
                'summary': 'Moderate diabetes risk (+40%)',
                'detail': 'One copy increases type 2 diabetes risk. Affects insulin secretion.',
                'recommendations': ['Maintain healthy weight', 'Limit refined carbs', 'Regular exercise', 'Periodic blood sugar monitoring']
            },
            'TT': {
                'risk': 'high',
                'summary': 'Higher diabetes risk (+80%)',
                'detail': 'Two copies significantly increase diabetes risk. Your pancreas may produce less insulin.',
                'recommendations': [
                    'Weight management is critical',
                    'Low glycemic diet recommended',
                    'Regular exercise improves insulin sensitivity',
                    'Consider regular HbA1c testing',
                    'This is highly modifiable with lifestyle'
                ]
            }
        }
    },
    'rs9939609': {
        'gene': 'FTO',
        'name': 'Obesity Risk',
        'category': 'disease',
        'subcategory': 'Weight & Metabolism',
        'genotypes': {
            'TT': {'risk': 'low', 'summary': 'Lower obesity risk', 'detail': 'No FTO risk allele.', 'recommendations': ['You have genetic advantage for weight management']},
            'AT': {'risk': 'medium', 'summary': 'Moderate obesity risk', 'detail': 'One risk allele. ~1.5kg higher average weight.', 'recommendations': ['Be mindful of portions', 'Regular activity important']},
            'AA': {
                'risk': 'high',
                'summary': 'Higher obesity risk',
                'detail': 'Two risk alleles. ~3kg higher average weight, increased appetite. NOT deterministic.',
                'recommendations': [
                    'You may need to work harder at weight management',
                    'High protein diet helps satiety',
                    'Exercise is especially important - this gene responds well',
                    'Adequate sleep critical',
                    'Don\'t skip meals'
                ]
            }
        }
    },
    'rs1801282': {
        'gene': 'PPARG',
        'name': 'Diabetes & Fat Storage',
        'category': 'disease',
        'subcategory': 'Diabetes',
        'genotypes': {
            'CC': {'risk': 'medium', 'summary': 'Common variant', 'detail': 'Standard insulin sensitivity.', 'recommendations': ['Maintain healthy weight']},
            'CG': {'risk': 'low', 'summary': 'Protective variant', 'detail': 'Associated with better insulin sensitivity.', 'recommendations': ['You have some protection against diabetes']},
            'GG': {'risk': 'low', 'summary': 'Protective (Ala/Ala)', 'detail': 'Rare protective genotype.', 'recommendations': ['Protective - still maintain healthy lifestyle']}
        }
    },
    'rs2187668': {
        'gene': 'HLA-DQ2.5',
        'name': 'Celiac Disease Risk',
        'category': 'disease',
        'subcategory': 'Autoimmune',
        'genotypes': {
            'CC': {'risk': 'low', 'summary': 'Low celiac risk', 'detail': 'No HLA-DQ2.5 variant.', 'recommendations': ['Celiac unlikely']},
            'CT': {
                'risk': 'medium',
                'summary': 'Celiac susceptibility',
                'detail': 'One copy of HLA-DQ2.5. Necessary but not sufficient for celiac.',
                'recommendations': ['If symptoms (bloating, fatigue), get tested', 'Don\'t go gluten-free before testing']
            },
            'TT': {
                'risk': 'high',
                'summary': 'High celiac susceptibility',
                'detail': 'Homozygous HLA-DQ2.5. Higher risk but not guaranteed.',
                'recommendations': ['Get tested if any symptoms', 'Must be eating gluten when tested']
            }
        }
    },
    'rs1800795': {
        'gene': 'IL6',
        'name': 'Inflammation (IL-6)',
        'category': 'disease',
        'subcategory': 'Inflammation',
        'genotypes': {
            'GG': {'risk': 'medium', 'summary': 'Higher IL-6 production', 'detail': 'Associated with higher inflammatory response.', 'recommendations': ['Anti-inflammatory diet important', 'Omega-3s, turmeric, reduce sugar']},
            'GC': {'risk': 'low', 'summary': 'Moderate IL-6', 'detail': 'Intermediate inflammation levels.', 'recommendations': ['Maintain anti-inflammatory lifestyle']},
            'CC': {'risk': 'low', 'summary': 'Lower IL-6 production', 'detail': 'Lower baseline inflammation.', 'recommendations': []}
        }
    },
    'rs1800629': {
        'gene': 'TNF',
        'name': 'Inflammation (TNF-α)',
        'category': 'disease',
        'subcategory': 'Inflammation',
        'genotypes': {
            'GG': {'risk': 'low', 'summary': 'Normal TNF-α', 'detail': 'Standard inflammatory response.', 'recommendations': []},
            'GA': {'risk': 'medium', 'summary': 'Increased TNF-α', 'detail': 'Higher inflammatory cytokine production.', 'recommendations': ['Anti-inflammatory diet', 'Manage stress']},
            'AA': {'risk': 'high', 'summary': 'High TNF-α production', 'detail': 'Prone to higher inflammation.', 'recommendations': ['Prioritize anti-inflammatory diet', 'Omega-3s essential', 'Avoid processed foods']}
        }
    },
    'rs6025': {
        'gene': 'F5',
        'name': 'Factor V Leiden (Blood Clots)',
        'category': 'disease',
        'subcategory': 'Cardiovascular',
        'genotypes': {
            'CC': {'risk': 'low', 'summary': 'No Factor V Leiden', 'detail': 'Normal clotting.', 'recommendations': []},
            'CT': {
                'risk': 'high',
                'summary': 'Factor V Leiden carrier',
                'detail': 'Heterozygous. 5-10x increased risk of blood clots (DVT, PE).',
                'recommendations': [
                    'Avoid prolonged immobility (flights, bed rest)',
                    'Stay hydrated',
                    'Discuss with doctor before hormonal contraceptives',
                    'Inform surgeons before procedures',
                    'Compression stockings for long travel'
                ]
            },
            'TT': {
                'risk': 'high',
                'summary': 'Homozygous Factor V Leiden',
                'detail': '50-100x increased clot risk. Significant thrombophilia.',
                'recommendations': [
                    'See hematologist',
                    'May need prophylactic anticoagulation',
                    'Avoid estrogen-containing contraceptives',
                    'High risk during pregnancy/surgery'
                ]
            }
        }
    },
    'rs1799963': {
        'gene': 'F2',
        'name': 'Prothrombin G20210A (Blood Clots)',
        'category': 'disease',
        'subcategory': 'Cardiovascular',
        'genotypes': {
            'GG': {'risk': 'low', 'summary': 'Normal prothrombin', 'detail': 'No increased clot risk from this gene.', 'recommendations': []},
            'GA': {
                'risk': 'high',
                'summary': 'Prothrombin mutation carrier',
                'detail': '3-4x increased clot risk.',
                'recommendations': ['Same precautions as Factor V Leiden', 'Discuss with doctor']
            },
            'AA': {
                'risk': 'high',
                'summary': 'Homozygous prothrombin mutation',
                'detail': 'Significant clot risk.',
                'recommendations': ['See hematologist', 'May need anticoagulation']
            }
        }
    },
    'rs4402960': {
        'gene': 'IGF2BP2',
        'name': 'Type 2 Diabetes Risk',
        'category': 'disease',
        'subcategory': 'Diabetes',
        'genotypes': {
            'GG': {'risk': 'low', 'summary': 'Lower diabetes risk', 'detail': 'No risk allele.', 'recommendations': []},
            'GT': {'risk': 'medium', 'summary': 'Slightly increased risk', 'detail': 'One risk allele.', 'recommendations': ['Maintain healthy weight']},
            'TT': {'risk': 'medium', 'summary': 'Increased diabetes risk', 'detail': 'Two risk alleles.', 'recommendations': ['Weight management important', 'Regular exercise']}
        }
    },
    'rs10811661': {
        'gene': 'CDKN2A/B',
        'name': 'Type 2 Diabetes Risk',
        'category': 'disease',
        'subcategory': 'Diabetes',
        'genotypes': {
            'CC': {'risk': 'low', 'summary': 'Lower diabetes risk', 'detail': 'Protective alleles.', 'recommendations': []},
            'CT': {'risk': 'medium', 'summary': 'Moderate risk', 'detail': 'One risk allele.', 'recommendations': ['Maintain healthy lifestyle']},
            'TT': {'risk': 'high', 'summary': 'Higher diabetes risk', 'detail': 'Common risk genotype.', 'recommendations': ['Weight and exercise especially important']}
        }
    },
    'rs1799983': {
        'gene': 'NOS3',
        'name': 'Nitric Oxide & Blood Pressure',
        'category': 'disease',
        'subcategory': 'Cardiovascular',
        'genotypes': {
            'GG': {'risk': 'low', 'summary': 'Normal NO production', 'detail': 'Good vascular function.', 'recommendations': []},
            'GT': {'risk': 'medium', 'summary': 'Reduced NO production', 'detail': 'May affect blood vessel relaxation.', 'recommendations': ['Support NO: beets, leafy greens, exercise']},
            'TT': {
                'risk': 'high',
                'summary': 'Low nitric oxide production',
                'detail': 'Associated with higher blood pressure and cardiovascular risk.',
                'recommendations': ['Nitrate-rich foods: beets, arugula, spinach', 'Regular aerobic exercise', 'Monitor blood pressure']
            }
        }
    },
    'rs1042522': {
        'gene': 'TP53',
        'name': 'p53 Tumor Suppressor',
        'category': 'disease',
        'subcategory': 'Cancer Risk',
        'genotypes': {
            'GG': {'risk': 'neutral', 'summary': 'Arg/Arg variant', 'detail': 'Better at inducing apoptosis (cancer cell death).', 'recommendations': ['Standard cancer screening']},
            'GC': {'risk': 'neutral', 'summary': 'Arg/Pro variant', 'detail': 'Intermediate function.', 'recommendations': ['Standard screening']},
            'CC': {'risk': 'neutral', 'summary': 'Pro/Pro variant', 'detail': 'Better at DNA repair. Neither is clearly better.', 'recommendations': ['Standard cancer screening']}
        }
    },

    # =========================================================================
    # DRUG RESPONSE (PHARMACOGENOMICS)
    # =========================================================================
    'rs1799853': {
        'gene': 'CYP2C9',
        'name': 'Warfarin Sensitivity (*2)',
        'category': 'drug',
        'subcategory': 'Blood Thinners',
        'genotypes': {
            'CC': {'risk': 'low', 'summary': 'Normal warfarin metabolism', 'detail': 'Standard dosing expected.', 'recommendations': ['Standard warfarin dosing if prescribed']},
            'CT': {
                'risk': 'high',
                'summary': 'Reduced warfarin metabolism',
                'detail': 'CYP2C9*2 carrier. May need lower warfarin dose.',
                'recommendations': ['Tell doctor before starting warfarin', 'May need 20-30% lower dose', 'More frequent INR monitoring initially']
            },
            'TT': {
                'risk': 'high',
                'summary': 'Significantly reduced warfarin metabolism',
                'detail': 'Homozygous *2. High sensitivity to warfarin.',
                'recommendations': ['Substantially lower warfarin dose needed', 'Must inform any prescribing doctor', 'Increased bleeding risk with standard doses']
            }
        }
    },
    'rs1057910': {
        'gene': 'CYP2C9',
        'name': 'Warfarin Sensitivity (*3)',
        'category': 'drug',
        'subcategory': 'Blood Thinners',
        'genotypes': {
            'AA': {'risk': 'low', 'summary': 'Normal metabolism', 'detail': 'No *3 allele.', 'recommendations': []},
            'AC': {
                'risk': 'high',
                'summary': 'CYP2C9*3 carrier - warfarin sensitive',
                'detail': '*3 has stronger effect than *2.',
                'recommendations': ['Significantly lower warfarin dose needed', 'Inform all doctors']
            },
            'CC': {
                'risk': 'high',
                'summary': 'Homozygous *3 - very warfarin sensitive',
                'detail': 'Very slow warfarin metabolism.',
                'recommendations': ['Much lower warfarin doses needed', 'High bleeding risk - careful monitoring']
            }
        }
    },
    'rs9923231': {
        'gene': 'VKORC1',
        'name': 'Warfarin Sensitivity (VKORC1)',
        'category': 'drug',
        'subcategory': 'Blood Thinners',
        'genotypes': {
            'GG': {'risk': 'low', 'summary': 'Lower warfarin sensitivity', 'detail': 'May need higher doses.', 'recommendations': ['May require higher warfarin doses']},
            'GA': {'risk': 'medium', 'summary': 'Intermediate sensitivity', 'detail': 'Typical response.', 'recommendations': ['Standard starting dose']},
            'AA': {
                'risk': 'high',
                'summary': 'High warfarin sensitivity',
                'detail': 'Low VKORC1 expression. Need much lower warfarin dose.',
                'recommendations': ['30-40% lower warfarin dose typically needed', 'Higher bleeding risk with standard doses']
            }
        }
    },
    'rs4244285': {
        'gene': 'CYP2C19',
        'name': 'Clopidogrel (Plavix) Response (*2)',
        'category': 'drug',
        'subcategory': 'Blood Thinners',
        'genotypes': {
            'GG': {'risk': 'low', 'summary': 'Normal clopidogrel activation', 'detail': 'Drug works as expected.', 'recommendations': []},
            'GA': {
                'risk': 'high',
                'summary': 'Reduced clopidogrel activation',
                'detail': 'Intermediate metabolizer. Reduced drug efficacy.',
                'recommendations': ['Clopidogrel may be less effective', 'Alternative drugs may be better: prasugrel, ticagrelor', 'Inform cardiologist']
            },
            'AA': {
                'risk': 'high',
                'summary': 'Poor clopidogrel metabolizer',
                'detail': 'Cannot activate clopidogrel effectively. Higher cardiovascular event risk on this drug.',
                'recommendations': ['Clopidogrel likely won\'t work for you', 'Need alternative: prasugrel or ticagrelor', 'Critical if you have stents']
            }
        }
    },
    'rs4149056': {
        'gene': 'SLCO1B1',
        'name': 'Statin Muscle Side Effects',
        'category': 'drug',
        'subcategory': 'Cholesterol Drugs',
        'genotypes': {
            'TT': {'risk': 'low', 'summary': 'Normal statin metabolism', 'detail': 'Lower risk of muscle problems.', 'recommendations': []},
            'TC': {
                'risk': 'medium',
                'summary': 'Increased statin myopathy risk',
                'detail': 'Higher risk of muscle pain/weakness on statins.',
                'recommendations': ['Start with lower statin doses', 'Report any muscle pain immediately', 'Pravastatin or rosuvastatin may be better tolerated']
            },
            'CC': {
                'risk': 'high',
                'summary': 'High statin myopathy risk',
                'detail': '17x increased risk of muscle problems with simvastatin.',
                'recommendations': ['Avoid high-dose simvastatin', 'Use pravastatin, rosuvastatin, or fluvastatin instead', 'Start low, go slow', 'CoQ10 may help']
            }
        }
    },
    'rs1065852': {
        'gene': 'CYP2D6',
        'name': 'Many Drug Metabolism (*4)',
        'category': 'drug',
        'subcategory': 'Multiple Drugs',
        'genotypes': {
            'GG': {'risk': 'low', 'summary': 'Normal CYP2D6 function', 'detail': 'Metabolizes codeine, tramadol, many antidepressants normally.', 'recommendations': []},
            'GA': {
                'risk': 'medium',
                'summary': 'Intermediate CYP2D6 metabolizer',
                'detail': 'Reduced metabolism of many drugs.',
                'recommendations': ['May need dose adjustments for: codeine, tramadol, tamoxifen, some antidepressants']
            },
            'AA': {
                'risk': 'high',
                'summary': 'Poor CYP2D6 metabolizer',
                'detail': 'Cannot metabolize many drugs effectively.',
                'recommendations': [
                    'Codeine WON\'T WORK for pain (can\'t convert to morphine)',
                    'Tramadol likely ineffective',
                    'Tamoxifen may not work - discuss alternatives',
                    'Many antidepressants need dose reduction',
                    'Inform all doctors'
                ]
            }
        }
    },
    'rs489693': {
        'gene': 'MC4R',
        'name': 'Antipsychotic Weight Gain',
        'category': 'drug',
        'subcategory': 'Psychiatric Drugs',
        'genotypes': {
            'GG': {'risk': 'low', 'summary': 'Lower weight gain risk', 'detail': 'Less prone to antipsychotic-induced weight gain.', 'recommendations': []},
            'GA': {'risk': 'medium', 'summary': 'Moderate weight gain risk', 'detail': 'Some increased risk.', 'recommendations': ['Monitor weight on antipsychotics']},
            'AA': {
                'risk': 'high',
                'summary': 'High weight gain risk on antipsychotics',
                'detail': 'More prone to weight gain on olanzapine, clozapine, etc.',
                'recommendations': ['Consider weight-neutral alternatives if possible', 'Proactive diet/exercise plan', 'Regular metabolic monitoring']
            }
        }
    },

    # =========================================================================
    # TRAITS
    # =========================================================================
    'rs12913832': {
        'gene': 'HERC2/OCA2',
        'name': 'Eye Color',
        'category': 'traits',
        'subcategory': 'Physical',
        'genotypes': {
            'AA': {'risk': 'neutral', 'summary': 'Brown eyes likely', 'detail': 'Dominant brown eye allele.', 'recommendations': []},
            'AG': {'risk': 'neutral', 'summary': 'Variable (likely brown or hazel)', 'detail': 'Heterozygous - usually brown.', 'recommendations': []},
            'GG': {'risk': 'neutral', 'summary': 'Blue eyes likely', 'detail': 'Major blue eye determinant.', 'recommendations': []}
        }
    },
    'rs1805007': {
        'gene': 'MC1R',
        'name': 'Red Hair & Fair Skin',
        'category': 'traits',
        'subcategory': 'Physical',
        'genotypes': {
            'CC': {'risk': 'neutral', 'summary': 'No red hair variant', 'detail': 'Dark pigment production normal.', 'recommendations': []},
            'CT': {'risk': 'neutral', 'summary': 'Red hair carrier', 'detail': 'May have reddish tints, fair skin, freckling.', 'recommendations': ['More sun-sensitive', 'Higher melanoma risk']},
            'TT': {'risk': 'medium', 'summary': 'Red hair likely, very fair skin', 'detail': 'Classic MC1R redhead variant.', 'recommendations': ['High sun sensitivity', 'Increased skin cancer risk', 'Always use sun protection']}
        }
    },
    'rs17822931': {
        'gene': 'ABCC11',
        'name': 'Earwax Type',
        'category': 'traits',
        'subcategory': 'Physical',
        'genotypes': {
            'CC': {'risk': 'neutral', 'summary': 'Wet earwax', 'detail': 'Common in Europeans/Africans. Also affects body odor.', 'recommendations': ['You likely need deodorant']},
            'CT': {'risk': 'neutral', 'summary': 'Wet earwax', 'detail': 'One copy sufficient for wet type.', 'recommendations': []},
            'TT': {'risk': 'neutral', 'summary': 'Dry earwax', 'detail': 'Common in East Asians. Also means less body odor.', 'recommendations': ['You may not need deodorant']}
        }
    },
    'rs4988235': {
        'gene': 'LCT',
        'name': 'Lactase Persistence',
        'category': 'traits',
        'subcategory': 'Digestion',
        'genotypes': {
            'TT': {'risk': 'neutral', 'summary': 'Lactose tolerant', 'detail': 'Can digest milk as adult.', 'recommendations': []},
            'CT': {'risk': 'neutral', 'summary': 'Lactose tolerant', 'detail': 'One copy sufficient.', 'recommendations': []},
            'CC': {'risk': 'neutral', 'summary': 'Lactose intolerant', 'detail': 'Cannot digest lactose. Ancestral human condition.', 'recommendations': ['Avoid or limit dairy']}
        }
    },
    'rs1726866': {
        'gene': 'TAS2R38',
        'name': 'Bitter Taste Perception',
        'category': 'traits',
        'subcategory': 'Taste',
        'genotypes': {
            'CC': {'risk': 'neutral', 'summary': 'Non-taster', 'detail': 'Don\'t taste bitter compound PROP/PTC strongly.', 'recommendations': ['May find cruciferous vegetables less bitter']},
            'CT': {'risk': 'neutral', 'summary': 'Medium taster', 'detail': 'Moderate bitter sensitivity.', 'recommendations': []},
            'TT': {'risk': 'neutral', 'summary': 'Super-taster', 'detail': 'Very sensitive to bitter compounds.', 'recommendations': ['May find broccoli, brussels sprouts, coffee more bitter']}
        }
    },
    'rs4481887': {
        'gene': 'OR6A2',
        'name': 'Cilantro Taste',
        'category': 'traits',
        'subcategory': 'Taste',
        'genotypes': {
            'GG': {'risk': 'neutral', 'summary': 'Likely enjoys cilantro', 'detail': 'Don\'t detect soapy aldehydes.', 'recommendations': []},
            'GA': {'risk': 'neutral', 'summary': 'Variable cilantro perception', 'detail': 'May taste soapy sometimes.', 'recommendations': []},
            'AA': {'risk': 'neutral', 'summary': 'Cilantro tastes like soap', 'detail': 'Detect soapy aldehyde compounds strongly.', 'recommendations': ['You\'re not imagining it - genetic cause']}
        }
    },
    'rs53576': {
        'gene': 'OXTR',
        'name': 'Oxytocin Receptor (Empathy/Social)',
        'category': 'traits',
        'subcategory': 'Behavior',
        'genotypes': {
            'GG': {'risk': 'neutral', 'summary': 'Higher empathy/social sensitivity', 'detail': 'More responsive to social cues.', 'recommendations': []},
            'AG': {'risk': 'neutral', 'summary': 'Intermediate', 'detail': 'Moderate oxytocin signaling.', 'recommendations': []},
            'AA': {'risk': 'neutral', 'summary': 'Lower social sensitivity', 'detail': 'Less affected by social cues.', 'recommendations': []}
        }
    },
    'rs1800497': {
        'gene': 'ANKK1/DRD2',
        'name': 'Dopamine Receptor Density',
        'category': 'traits',
        'subcategory': 'Behavior',
        'genotypes': {
            'CC': {'risk': 'neutral', 'summary': 'Normal dopamine receptor density', 'detail': 'Standard reward sensitivity.', 'recommendations': []},
            'CT': {'risk': 'neutral', 'summary': 'Reduced receptor density', 'detail': 'May need more stimulation for reward.', 'recommendations': ['May be more prone to novelty-seeking']},
            'TT': {'risk': 'medium', 'summary': 'Low dopamine receptor density', 'detail': 'Taq1A polymorphism. Higher addiction vulnerability.', 'recommendations': ['Higher risk for addiction behaviors', 'Be cautious with substances']}
        }
    },
    'rs1801260': {
        'gene': 'CLOCK',
        'name': 'Circadian Rhythm (Night Owl)',
        'category': 'traits',
        'subcategory': 'Sleep',
        'genotypes': {
            'AA': {'risk': 'neutral', 'summary': 'Typical circadian rhythm', 'detail': 'Normal sleep-wake timing.', 'recommendations': []},
            'AG': {'risk': 'neutral', 'summary': 'Slight night owl tendency', 'detail': 'May prefer later bedtimes.', 'recommendations': ['Morning light exposure helps']},
            'GG': {'risk': 'neutral', 'summary': 'Strong night owl tendency', 'detail': 'Circadian rhythm runs later.', 'recommendations': ['Morning bright light helpful', 'May struggle with early schedules']}
        }
    },
    'rs73598374': {
        'gene': 'ADA',
        'name': 'Deep Sleep Quality',
        'category': 'traits',
        'subcategory': 'Sleep',
        'genotypes': {
            'CC': {'risk': 'neutral', 'summary': 'Normal adenosine metabolism', 'detail': 'Standard sleep homeostasis.', 'recommendations': []},
            'CT': {'risk': 'neutral', 'summary': 'More efficient deep sleep', 'detail': 'May need slightly less sleep.', 'recommendations': []},
            'TT': {'risk': 'neutral', 'summary': 'Very efficient deep sleep', 'detail': 'Natural short sleepers may have this.', 'recommendations': ['You may genuinely need less sleep']}
        }
    },
    'rs4680_traits': {  # Same SNP but in traits context
        'gene': 'COMT',
        'name': 'Pain Sensitivity',
        'category': 'traits',
        'subcategory': 'Pain',
        'genotypes': {
            'GG': {'risk': 'neutral', 'summary': 'Higher pain tolerance', 'detail': 'Val/Val - faster dopamine/catecholamine clearance.', 'recommendations': []},
            'AG': {'risk': 'neutral', 'summary': 'Intermediate pain sensitivity', 'detail': 'Val/Met.', 'recommendations': []},
            'AA': {'risk': 'neutral', 'summary': 'Lower pain tolerance', 'detail': 'Met/Met - slower clearance, more pain sensitive.', 'recommendations': ['May need more pain management consideration']}
        }
    },
    'rs1815739': {
        'gene': 'ACTN3',
        'name': 'Muscle Type (Athlete Gene)',
        'category': 'traits',
        'subcategory': 'Athletic',
        'genotypes': {
            'CC': {'risk': 'neutral', 'summary': 'Power/Sprint muscle type', 'detail': 'Functional alpha-actinin-3. Fast-twitch fibers.', 'recommendations': ['Better suited for power/sprint sports']},
            'CT': {'risk': 'neutral', 'summary': 'Mixed muscle type', 'detail': 'Intermediate between power and endurance.', 'recommendations': ['Versatile athletic potential']},
            'TT': {'risk': 'neutral', 'summary': 'Endurance muscle type', 'detail': 'No alpha-actinin-3. More slow-twitch fibers.', 'recommendations': ['Better suited for endurance sports', 'May recover faster']}
        }
    },

    # =========================================================================
    # CARRIER STATUS (Recessive Disease Carriers)
    # =========================================================================
    'rs113993960': {
        'gene': 'CFTR',
        'name': 'Cystic Fibrosis Carrier (ΔF508)',
        'category': 'carrier',
        'subcategory': 'Lung/Digestive',
        'genotypes': {
            'normal': {'risk': 'low', 'summary': 'Not a carrier', 'detail': 'No ΔF508 mutation.', 'recommendations': []},
            'carrier': {
                'risk': 'medium',
                'summary': 'Cystic Fibrosis carrier',
                'detail': 'You carry one copy of ΔF508. You\'re healthy but can pass it on.',
                'recommendations': ['Partner should be tested if planning children', 'If both carriers: 25% chance affected child']
            },
            'affected': {'risk': 'high', 'summary': 'Two copies - affected', 'detail': 'Would have cystic fibrosis.', 'recommendations': ['This indicates CF disease']}
        }
    },
    'rs334': {
        'gene': 'HBB',
        'name': 'Sickle Cell Carrier',
        'category': 'carrier',
        'subcategory': 'Blood',
        'genotypes': {
            'TT': {'risk': 'low', 'summary': 'No sickle cell trait', 'detail': 'Normal hemoglobin.', 'recommendations': []},
            'AT': {
                'risk': 'medium',
                'summary': 'Sickle Cell Trait (carrier)',
                'detail': 'One copy of HbS. Generally healthy but can pass it on. Provides malaria resistance.',
                'recommendations': ['Partner testing recommended if planning children', 'Inform doctors before surgery', 'Rare complications at extreme altitude/dehydration']
            },
            'AA': {'risk': 'high', 'summary': 'Sickle Cell Disease', 'detail': 'Two copies - affected.', 'recommendations': ['Indicates sickle cell disease']}
        }
    },
}


def get_snps_by_category(category: str) -> dict:
    """Get all SNPs for a specific category."""
    return {rsid: data for rsid, data in HEALTH_SNPS.items() if data.get('category') == category}


def generate_health_report(matches: list[dict], output_path: Path) -> Path:
    """Generate comprehensive health report with tabs."""

    matches_by_rsid = {m['rsid'].lower(): m for m in matches}

    # Load interpretations for gene names in database
    interp_path = Path.home() / 'OneDrive/dna/cache/interpretations.json'
    interpretations = {}
    if interp_path.exists():
        with open(interp_path) as f:
            interpretations = json.load(f)

    # Collect results by category
    results_by_category = {
        'nutrition': [],
        'disease': [],
        'drug': [],
        'traits': [],
        'carrier': []
    }

    for rsid, snp_info in HEALTH_SNPS.items():
        match = matches_by_rsid.get(rsid.lower())
        category = snp_info.get('category', 'other')

        if match:
            genotype = match.get('genotype', '')
            geno_info = snp_info['genotypes'].get(genotype, {})

            if geno_info:
                result = {
                    'rsid': rsid,
                    'gene': snp_info['gene'],
                    'name': snp_info['name'],
                    'subcategory': snp_info.get('subcategory', ''),
                    'genotype': genotype,
                    'found': True,
                    **geno_info
                }
            else:
                result = {
                    'rsid': rsid,
                    'gene': snp_info['gene'],
                    'name': snp_info['name'],
                    'subcategory': snp_info.get('subcategory', ''),
                    'genotype': genotype,
                    'found': True,
                    'risk': 'unknown',
                    'summary': f'Genotype {genotype} - not in database',
                    'detail': '',
                    'recommendations': []
                }
        else:
            # Not in VCF - likely reference
            first_geno = list(snp_info['genotypes'].keys())[0]
            geno_info = snp_info['genotypes'][first_geno]
            result = {
                'rsid': rsid,
                'gene': snp_info['gene'],
                'name': snp_info['name'],
                'subcategory': snp_info.get('subcategory', ''),
                'genotype': f'{first_geno} (likely)',
                'found': False,
                **geno_info,
                'detail': geno_info.get('detail', '') + ' (Not in VCF - likely reference genotype)'
            }

        if category in results_by_category:
            results_by_category[category].append(result)

    # Sort each category by risk
    risk_order = {'high': 0, 'medium': 1, 'neutral': 2, 'low': 3, 'unknown': 4}
    for cat in results_by_category:
        results_by_category[cat].sort(key=lambda x: risk_order.get(x.get('risk', 'unknown'), 5))

    # Generate HTML
    html = generate_tabbed_html(results_by_category, matches, interpretations)

    html_path = output_path.with_name('health_report.html')
    with open(html_path, 'w') as f:
        f.write(html)

    print(f"Generated health report: {html_path}")
    return html_path


def generate_tabbed_html(results: dict, all_matches: list, interpretations: dict) -> str:
    """Generate HTML with tabbed interface."""

    # Count high-risk items per category
    def count_risk(items, risk_level):
        return len([i for i in items if i.get('risk') == risk_level])

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>Comprehensive Health Report</title>
    <style>
        * {{ box-sizing: border-box; margin: 0; padding: 0; }}
        body {{
            font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif;
            background: #0d1117;
            color: #e6edf3;
            line-height: 1.6;
        }}
        .container {{ max-width: 1100px; margin: 0 auto; padding: 20px; }}

        /* Header */
        header {{
            background: linear-gradient(135deg, #238636 0%, #1f6feb 100%);
            padding: 40px;
            border-radius: 16px;
            margin-bottom: 20px;
            text-align: center;
        }}
        h1 {{ font-size: 2.2em; margin-bottom: 10px; }}
        .subtitle {{ opacity: 0.9; }}

        /* Tabs */
        .tabs {{
            display: flex;
            gap: 5px;
            margin-bottom: 0;
            flex-wrap: wrap;
            background: #161b22;
            padding: 10px 10px 0;
            border-radius: 12px 12px 0 0;
            border: 1px solid #30363d;
            border-bottom: none;
        }}
        .tab {{
            padding: 12px 20px;
            background: #21262d;
            border: none;
            border-radius: 8px 8px 0 0;
            color: #8b949e;
            cursor: pointer;
            font-size: 14px;
            font-weight: 500;
            transition: all 0.2s;
            display: flex;
            align-items: center;
            gap: 8px;
        }}
        .tab:hover {{ background: #30363d; color: #e6edf3; }}
        .tab.active {{
            background: #0d1117;
            color: #e6edf3;
            border: 1px solid #30363d;
            border-bottom: 1px solid #0d1117;
            margin-bottom: -1px;
        }}
        .tab-badge {{
            background: #f85149;
            color: white;
            padding: 2px 8px;
            border-radius: 10px;
            font-size: 11px;
        }}
        .tab-badge.medium {{ background: #d29922; }}
        .tab-badge.neutral {{ background: #8b949e; }}

        /* Tab Content */
        .tab-content {{
            display: none;
            background: #0d1117;
            border: 1px solid #30363d;
            border-radius: 0 0 12px 12px;
            padding: 20px;
        }}
        .tab-content.active {{ display: block; }}

        /* Disclaimer */
        .disclaimer {{
            background: #161b22;
            border: 1px solid #d29922;
            border-radius: 8px;
            padding: 15px;
            margin-bottom: 20px;
            font-size: 0.9em;
        }}
        .disclaimer strong {{ color: #d29922; }}

        /* SNP Cards */
        .snp-grid {{ display: flex; flex-direction: column; gap: 12px; }}
        .snp-card {{
            background: #161b22;
            border: 1px solid #30363d;
            border-radius: 10px;
            padding: 16px;
            border-left: 4px solid #30363d;
        }}
        .snp-card.risk-high {{ border-left-color: #f85149; }}
        .snp-card.risk-medium {{ border-left-color: #d29922; }}
        .snp-card.risk-low {{ border-left-color: #3fb950; }}
        .snp-card.not-found {{ opacity: 0.7; }}

        .snp-header {{
            display: flex;
            justify-content: space-between;
            align-items: flex-start;
            margin-bottom: 8px;
            flex-wrap: wrap;
            gap: 10px;
        }}
        .snp-title {{
            display: flex;
            align-items: center;
            gap: 8px;
            flex-wrap: wrap;
        }}
        .gene-name {{ font-weight: 700; color: #58a6ff; font-size: 1.1em; }}
        .snp-name {{ color: #8b949e; font-size: 0.95em; }}
        .rsid {{
            font-family: monospace;
            background: #21262d;
            padding: 2px 8px;
            border-radius: 4px;
            font-size: 0.85em;
            color: #8b949e;
        }}
        .rsid a {{ color: inherit; text-decoration: none; }}
        .rsid a:hover {{ color: #58a6ff; }}
        .genotype {{
            font-family: monospace;
            background: #21262d;
            padding: 4px 10px;
            border-radius: 4px;
            font-weight: 600;
        }}
        .risk-badge {{
            padding: 3px 10px;
            border-radius: 12px;
            font-size: 0.75em;
            font-weight: 600;
            text-transform: uppercase;
        }}
        .risk-badge.high {{ background: #f8514922; color: #f85149; }}
        .risk-badge.medium {{ background: #d2992222; color: #d29922; }}
        .risk-badge.low {{ background: #3fb95022; color: #3fb950; }}
        .risk-badge.neutral {{ background: #8b949e22; color: #8b949e; }}

        .snp-summary {{ font-size: 1.05em; margin-bottom: 6px; }}
        .snp-detail {{ color: #8b949e; font-size: 0.9em; margin-bottom: 10px; }}

        .recommendations {{
            background: #0d1117;
            border-radius: 6px;
            padding: 12px;
            margin-top: 10px;
        }}
        .recommendations h4 {{
            color: #3fb950;
            font-size: 0.8em;
            text-transform: uppercase;
            margin-bottom: 8px;
        }}
        .recommendations ul {{ list-style: none; }}
        .recommendations li {{
            padding: 6px 0 6px 20px;
            position: relative;
            font-size: 0.9em;
            border-bottom: 1px solid #21262d;
        }}
        .recommendations li:last-child {{ border-bottom: none; }}
        .recommendations li::before {{
            content: "→";
            position: absolute;
            left: 0;
            color: #3fb950;
        }}

        .subcategory-header {{
            background: #21262d;
            padding: 10px 15px;
            border-radius: 8px;
            margin: 20px 0 10px;
            font-weight: 600;
            color: #8b949e;
        }}
        .subcategory-header:first-child {{ margin-top: 0; }}

        /* Database Tab */
        .db-controls {{
            display: flex;
            gap: 15px;
            align-items: center;
            margin-bottom: 15px;
            flex-wrap: wrap;
        }}
        .db-controls input {{
            flex: 1;
            min-width: 250px;
            padding: 10px 15px;
            border: 1px solid #30363d;
            border-radius: 6px;
            background: #161b22;
            color: #e6edf3;
        }}
        .db-controls select {{
            padding: 10px 15px;
            border: 1px solid #30363d;
            border-radius: 6px;
            background: #161b22;
            color: #e6edf3;
        }}
        .db-count {{ color: #8b949e; }}

        .db-table-wrap {{
            max-height: 500px;
            overflow-y: auto;
            border: 1px solid #30363d;
            border-radius: 8px;
        }}
        .db-table {{ width: 100%; border-collapse: collapse; font-size: 13px; }}
        .db-table thead {{
            position: sticky;
            top: 0;
            background: #21262d;
        }}
        .db-table th {{
            text-align: left;
            padding: 10px 12px;
            color: #8b949e;
            font-size: 11px;
            text-transform: uppercase;
        }}
        .db-table td {{
            padding: 8px 12px;
            border-bottom: 1px solid #21262d;
        }}
        .db-table tr:hover {{ background: #161b22; }}
        .db-table a {{ color: #58a6ff; text-decoration: none; }}
        .db-table a:hover {{ text-decoration: underline; }}
        .gene-cell {{ color: #3fb950; }}

        footer {{
            text-align: center;
            padding: 30px;
            color: #6e7681;
            font-size: 0.85em;
        }}
    </style>
</head>
<body>
    <div class="container">
        <header>
            <h1>Comprehensive Health Report</h1>
            <p class="subtitle">Based on your genetic data • Generated {datetime.now().strftime('%B %d, %Y')}</p>
        </header>

        <div class="tabs">
            <button class="tab active" onclick="showTab('nutrition')">
                Nutrition
                {f'<span class="tab-badge">{count_risk(results["nutrition"], "high")}</span>' if count_risk(results["nutrition"], "high") else ''}
            </button>
            <button class="tab" onclick="showTab('disease')">
                Disease Risk
                {f'<span class="tab-badge">{count_risk(results["disease"], "high")}</span>' if count_risk(results["disease"], "high") else ''}
            </button>
            <button class="tab" onclick="showTab('drug')">
                Drug Response
                {f'<span class="tab-badge">{count_risk(results["drug"], "high")}</span>' if count_risk(results["drug"], "high") else ''}
            </button>
            <button class="tab" onclick="showTab('traits')">
                Traits
            </button>
            <button class="tab" onclick="showTab('carrier')">
                Carrier Status
                {f'<span class="tab-badge medium">{count_risk(results["carrier"], "medium")}</span>' if count_risk(results["carrier"], "medium") else ''}
            </button>
            <button class="tab" onclick="showTab('database')">
                Full Database
            </button>
        </div>
"""

    # Generate content for each tab
    tab_names = {
        'nutrition': 'Nutrition & Metabolism',
        'disease': 'Disease Risk',
        'drug': 'Drug Response',
        'traits': 'Traits',
        'carrier': 'Carrier Status'
    }

    disclaimers = {
        'disease': 'These are risk factors, not diagnoses. Many people with "high risk" variants never develop disease, and lifestyle factors often matter more than genetics. Consult a healthcare provider for personalized advice.',
        'drug': 'This information is for discussion with your doctor. Never change medications without medical supervision. Pharmacogenomic testing through your healthcare system provides clinical-grade results.',
        'carrier': 'Carrier status means you carry one copy of a recessive gene variant. You are healthy, but could pass it to children. If planning a family, your partner may want to be tested.'
    }

    for cat_id, cat_name in tab_names.items():
        is_active = 'active' if cat_id == 'nutrition' else ''
        html += f"""
        <div id="{cat_id}" class="tab-content {is_active}">
            <h2 style="margin-bottom: 15px;">{cat_name}</h2>
"""

        if cat_id in disclaimers:
            html += f"""
            <div class="disclaimer">
                <strong>Important:</strong> {disclaimers[cat_id]}
            </div>
"""

        html += '<div class="snp-grid">'

        # Group by subcategory
        subcategories = {}
        for item in results[cat_id]:
            subcat = item.get('subcategory', 'Other')
            if subcat not in subcategories:
                subcategories[subcat] = []
            subcategories[subcat].append(item)

        for subcat, items in subcategories.items():
            html += f'<div class="subcategory-header">{subcat}</div>'

            for snp in items:
                risk = snp.get('risk', 'neutral')
                not_found = ' not-found' if not snp.get('found') else ''

                html += f"""
                <div class="snp-card risk-{risk}{not_found}">
                    <div class="snp-header">
                        <div class="snp-title">
                            <span class="gene-name">{snp['gene']}</span>
                            <span class="snp-name">{snp['name']}</span>
                            <span class="rsid"><a href="https://www.snpedia.com/index.php/{snp['rsid']}" target="_blank">{snp['rsid']}</a></span>
                        </div>
                        <div style="display: flex; gap: 8px; align-items: center;">
                            <span class="genotype">{snp['genotype']}</span>
                            <span class="risk-badge {risk}">{risk}</span>
                        </div>
                    </div>
                    <div class="snp-summary">{snp.get('summary', '')}</div>
                    <div class="snp-detail">{snp.get('detail', '')}</div>
"""
                if snp.get('recommendations'):
                    html += """
                    <div class="recommendations">
                        <h4>Recommendations</h4>
                        <ul>
"""
                    for rec in snp['recommendations']:
                        html += f"<li>{rec}</li>"
                    html += "</ul></div>"

                html += "</div>"

        html += "</div></div>"

    # Database tab
    snps_with_genes = [m for m in all_matches if interpretations.get(m['rsid'].lower(), {}).get('gene')][:5000]

    html += f"""
        <div id="database" class="tab-content">
            <h2 style="margin-bottom: 15px;">Full SNP Database</h2>
            <p style="color: #8b949e; margin-bottom: 15px;">Search all {len(snps_with_genes):,} of your genetic variants with known genes. Click rsID to view on SNPedia.</p>

            <div class="db-controls">
                <input type="text" id="db-search" placeholder="Search by rsID or gene name...">
                <span class="db-count">Showing <span id="db-visible">{len(snps_with_genes):,}</span></span>
            </div>

            <div class="db-table-wrap">
                <table class="db-table" id="snp-table">
                    <thead>
                        <tr>
                            <th>rsID</th>
                            <th>Gene</th>
                            <th>Genotype</th>
                            <th>Chromosome</th>
                            <th>Position</th>
                        </tr>
                    </thead>
                    <tbody>
"""

    for match in snps_with_genes:
        rsid = match.get('rsid', '')
        interp = interpretations.get(rsid.lower(), {})
        gene = interp.get('gene', '')
        genotype = match.get('genotype', '')
        chrom = match.get('chromosome', '').replace('chr', '')
        pos = match.get('position', '')

        html += f"""<tr data-rsid="{rsid.lower()}" data-gene="{gene.lower()}">
            <td><a href="https://www.snpedia.com/index.php/{rsid}" target="_blank">{rsid}</a></td>
            <td class="gene-cell">{gene}</td>
            <td><code>{genotype}</code></td>
            <td>{chrom}</td>
            <td>{pos:,}</td>
        </tr>
"""

    html += """
                    </tbody>
                </table>
            </div>
        </div>

        <footer>
            Data sources: SNPedia, peer-reviewed research<br>
            This report is for informational purposes only. Consult healthcare providers for medical decisions.
        </footer>
    </div>

    <script>
        function showTab(tabId) {
            document.querySelectorAll('.tab').forEach(t => t.classList.remove('active'));
            document.querySelectorAll('.tab-content').forEach(c => c.classList.remove('active'));
            document.querySelector(`[onclick="showTab('${tabId}')"]`).classList.add('active');
            document.getElementById(tabId).classList.add('active');
        }

        // Database search
        const dbSearch = document.getElementById('db-search');
        const dbTable = document.getElementById('snp-table');
        const dbRows = dbTable ? dbTable.querySelectorAll('tbody tr') : [];
        const dbVisible = document.getElementById('db-visible');

        if (dbSearch) {
            dbSearch.addEventListener('input', function() {
                const search = this.value.toLowerCase();
                let visible = 0;
                dbRows.forEach(row => {
                    const rsid = row.dataset.rsid || '';
                    const gene = row.dataset.gene || '';
                    const match = !search || rsid.includes(search) || gene.includes(search);
                    row.style.display = match ? '' : 'none';
                    if (match) visible++;
                });
                dbVisible.textContent = visible.toLocaleString();
            });
        }
    </script>
</body>
</html>
"""

    return html


if __name__ == "__main__":
    from pathlib import Path
    import json

    matches_path = Path.home() / "OneDrive/dna/cache/matches.json"
    output_path = Path.home() / "OneDrive/dna/output/health_report"

    if matches_path.exists():
        with open(matches_path) as f:
            matches = json.load(f)
        generate_health_report(matches, output_path)
    else:
        print(f"Matches file not found: {matches_path}")
