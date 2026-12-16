#include <unistd.h>
#include <sys/types.h>
#include <clocale>

#include <QtGui>

#ifdef Q_WS_MAC
// #include <QMacStyle>
#endif

#include "main_window.h"

static char EMessage[1000];

int main(int argc, char *argv[])
{ Error_Buffer = EMessage;

  QApplication app(argc, argv);

  //  On Linux Qt sets the C locale from the environment, so with e.g. de_DE or es_ES
  //    printf("%f") writes "0,32" and coordinates can no longer be read back.
  //    Keep C-library number formatting in the "C" locale.

  setlocale(LC_NUMERIC,"C");

  DotWindow::openDialog = new OpenDialog(NULL);

  DotWindow::openFile();

  return app.exec();
}
