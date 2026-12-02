"""Installation must be offered before Pythia8, on the configured interface."""
import ast
from pathlib import Path
import types
import unittest
from unittest.mock import patch

import data_install
from indirect import indirect_compat

ROOT=Path(__file__).resolve().parents[1]
TREE=ast.parse((ROOT/'maddm_interface.py').read_text())
CLASS=next(n for n in TREE.body if isinstance(n,ast.ClassDef) and n.name=='MadDM_interface')
NAMES=('prepare_python_requirements','install_indirect','install_rapidd','check_unzip')
ENV=dict(data_install=data_install,MG5DIR=str(ROOT),
         logger=types.SimpleNamespace(info=lambda *a:None,warning=lambda *a:None),
         AskMadDMInstaller=object,MadGraph5Error=RuntimeError,
         shutil=__import__('shutil'),subprocess=__import__('subprocess'),os=__import__('os'),Path=Path,
         MDMDIR=str(ROOT),pjoin=__import__('os').path.join,indirect_compat=indirect_compat)
for node in CLASS.body:
    if isinstance(node,ast.FunctionDef) and node.name in NAMES:
        exec(compile(ast.Module(body=[node],type_ignores=[]),'<main interface>','exec'),ENV)


class PromptTests(unittest.TestCase):
    def harness(self, answer):
        class Interface:
            prepare_python_requirements=ENV['prepare_python_requirements']
            install_indirect=ENV['install_indirect']
            InvalidCmd=RuntimeError
            options=dict(maddm_first_indirect=True)
            def ask(self, text, default, choices=None, **kwargs):
                events.append(('ask',text,kwargs))
                if 'required packages through' in text:
                    return answer
                return {'pythia8':'install','cosmixs':'install'}
            def do_install(self,name):events.append(('install',name))
            def exec_cmd(self,line):events.append(('command',line))
        events=[]
        return Interface(),events

    def test_acceptance_checks_before_source_menu_and_pythia(self):
        interface,events=self.harness('y')
        with patch.object(data_install,'missing_python_requirements',side_effect=[['matplotlib'],[]]), \
             patch.object(data_install,'python_install_command',return_value=('conda',['conda'])), \
             patch.object(data_install,'install_python_requirements',side_effect=lambda *a,**kw:events.append(('python','install'))):
            interface.install_indirect()
        self.assertEqual(events[0][0],'ask')
        self.assertIn('through conda [y]',events[0][1])
        self.assertIs(events[0][2]['timeout'],False)
        self.assertLess(events.index(('python','install')),events.index(('install','pythia8')))

    def test_manual_choice_skips_pythia_and_preserves_first_use(self):
        interface,events=self.harness('n')
        with patch.object(data_install,'missing_python_requirements',return_value=['matplotlib']), \
             patch.object(data_install,'python_install_command',return_value=('pip',['pip'])):
            interface.install_indirect()
        self.assertFalse(any(event[0] in ('install','command') for event in events))
        self.assertTrue(interface.options['maddm_first_indirect'])

    def test_explicit_pythia_target_has_a_preflight_and_constructor_never_asks(self):
        source=(ROOT/'maddm_interface.py').read_text()
        block=source[source.index("if package == 'pythia8':"):source.index("if not shutil.which('rsync')")]
        self.assertIn('prepare_python_requirements(build_tools=True)',block)
        run=ast.parse((ROOT/'maddm_run_interface.py').read_text())
        cls=next(n for n in run.body if isinstance(n,ast.ClassDef) and n.name=='MADDMRunCmd')
        init=next(n for n in cls.body if isinstance(n,ast.FunctionDef) and n.name=='__init__')
        ensure=next(n for n in ast.walk(init) if isinstance(n,ast.Call) and isinstance(n.func,ast.Attribute) and n.func.attr=='ensure_python_requirements')
        ask=next(k.value for k in ensure.keywords if k.arg=='ask')
        self.assertIsNone(ask.value)


    def rapidd_interface(self, answer, questions):
        class Interface:
            install_rapidd=ENV['install_rapidd']
            rapidd_dir=str(ROOT/'vendor'/'RAPIDD_for_DM')
            options={}
            def is_rapidd_downloaded(self):return True
            def get_rapidd_lib(self):return str(ROOT/'no_such_library')
            def ask(self,text,default,choices=None,**kwargs):
                questions.append((text,default))
                return answer
        return Interface()

    def test_old_cmake_is_offered_and_declining_stops_the_build(self):
        errors,questions=[],[]
        logger=types.SimpleNamespace(info=lambda *a:None,error=lambda *a:errors.append(a[0]))
        with patch.dict(ENV,logger=logger), \
             patch.object(ENV['shutil'],'which',return_value='/usr/bin/cmake'), \
             patch.object(data_install,'cmake_executable',return_value=None), \
             patch.object(data_install,'outdated_cmake',return_value='3.10.2'), \
             patch.object(data_install,'install_cmake') as install, \
             patch.object(ENV['subprocess'],'run') as run:
            self.assertFalse(self.rapidd_interface('n',questions).install_rapidd())
        install.assert_not_called()
        run.assert_not_called()
        self.assertIn('cmake 3.13 or later (found 3.10.2)',questions[0][0])
        self.assertEqual(questions[0][1],'y')
        self.assertIn('install cmake 3.13 or later',errors[0])

    def test_accepted_cmake_is_installed_and_used_for_the_build(self):
        questions=[]
        done=__import__('subprocess').CompletedProcess([],0,stdout='')
        with patch.dict(ENV,logger=types.SimpleNamespace(info=lambda *a:None,error=lambda *a:None)), \
             patch.object(ENV['shutil'],'which',return_value=None), \
             patch.object(data_install,'cmake_executable',return_value=None), \
             patch.object(data_install,'install_cmake',return_value='/tools/bin/cmake') as install, \
             patch.object(ENV['subprocess'],'run',return_value=done) as run:
            self.rapidd_interface('y',questions).install_rapidd()
        self.assertIn('(not found)',questions[0][0])
        install.assert_called_once()
        self.assertEqual([call.args[0][0] for call in run.call_args_list],['/tools/bin/cmake']*2)

    def test_python_headers_are_reported_when_indirect_detection_is_generated(self):
        interface,events=self.harness('n')
        warnings=[]
        with patch.dict(ENV,logger=types.SimpleNamespace(info=lambda *a:None,warning=lambda *a:warnings.append(a))), \
             patch.object(indirect_compat,'missing_python_headers',return_value='/usr/include/python3.12'), \
             patch.object(data_install,'missing_python_requirements',return_value=[]):
            interface.install_indirect()
        self.assertIn('Python.h',warnings[0][0])
        self.assertEqual(warnings[0][1],'/usr/include/python3.12')
        warnings.clear()
        with patch.dict(ENV,logger=types.SimpleNamespace(info=lambda *a:None,warning=lambda *a:warnings.append(a))), \
             patch.object(indirect_compat,'missing_python_headers',return_value=None), \
             patch.object(data_install,'missing_python_requirements',return_value=[]):
            interface.install_indirect()
        self.assertEqual(warnings,[])

    def test_missing_unzip_is_reported_before_a_model_download(self):
        warnings=[]
        check=ENV['check_unzip']
        with patch.dict(ENV,logger=types.SimpleNamespace(warning=lambda *a:warnings.append(a[0])),
                        MG5DIR=str(ROOT/'no_such_mg5')), \
             patch.object(ENV['shutil'],'which',return_value=None):
            check(['DMsimp_s_spin1-full'])
            self.assertIn('install unzip',warnings[0])
            warnings.clear()
            check([str(ROOT)]); check([]); check(['--modelname'])
            self.assertEqual(warnings,[])
        with patch.dict(ENV,logger=types.SimpleNamespace(warning=lambda *a:warnings.append(a[0]))), \
             patch.object(ENV['shutil'],'which',return_value='/usr/bin/unzip'):
            check(['DMsimp_s_spin1'])
        self.assertEqual(warnings,[])


if __name__=='__main__':unittest.main()
